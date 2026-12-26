#!/usr/bin/env python3
"""Train one VGAE per cell cluster and rank peak pairs by Pearson correlation.

Windows from one cluster share a model. Supply trusted *_windows.pkl and
*_distances.pkl files. The merged pairs table and per-window results are
written by default. Use --pairs-only for large datasets.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import os
import pickle
import random
import shutil
import sqlite3
import tempfile
from contextlib import ExitStack, closing, nullcontext
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
from scipy.sparse import csr_matrix
from scipy.spatial.distance import cdist
from sklearn.metrics import average_precision_score, roc_auc_score
import torch
from torch import nn
from torch.nn import functional as F


# -------- 同一细胞类型内的重复峰对合并 --------
class PairWriter:
    """仅写入不同峰的上三角，跨窗口对同一无向峰对取算术平均。

    任一窗口的 Pearson 为 NaN 时，该对的 Pearson 输出 NA。
    n_windows 为该峰对出现的窗口总数。
    """

    _upsert = """
        INSERT INTO pairs (a, b, sp, n) VALUES (?, ?, ?, 1)
        ON CONFLICT (a, b) DO UPDATE SET
            sp = pairs.sp + excluded.sp,
            n = pairs.n + 1
    """

    def __init__(self, path):
        self.path = Path(path)
        self._db = None

    def __enter__(self):
        if self._db is not None:
            raise RuntimeError("PairWriter 已打开")
        if os.path.lexists(self.path):
            raise FileExistsError(self.path)
        self.path.parent.mkdir(parents=True, exist_ok=True)
        with ExitStack() as stack:
            tmp = tempfile.TemporaryDirectory(dir=self.path.parent, prefix=".pairs_")
            self._tmp = Path(stack.enter_context(tmp))
            db = stack.enter_context(closing(sqlite3.connect(self._tmp / "pairs.db")))
            # 以峰对为主键，避免额外的行号索引和导出时的全表排序。
            db.execute("""
                CREATE TABLE pairs (
                    a TEXT NOT NULL, b TEXT NOT NULL,
                    sp REAL, n INTEGER NOT NULL,
                    PRIMARY KEY (a, b)
                ) WITHOUT ROWID
            """)
            self._stack = stack.pop_all()
            self._db = db
        return self

    @staticmethod
    def _rows(ids, pearson):
        for i, a in enumerate(ids):
            p = pearson[i, i + 1:]
            if np.isinf(p).any():
                raise ValueError("Pearson 不允许无穷值")
            for j, x in enumerate(p, start=i + 1):
                b = ids[j]
                left, right = (a, b) if a < b else (b, a)
                # SQL 中 NULL 加任意数仍是 NULL，确保缺失值不会变成零。
                yield left, right, None if x != x else float(x)

    def add(self, ids, pearson):
        """同一窗口只调用一次。相关矩阵的行列顺序必须与 ids 一致。"""
        if self._db is None:
            raise RuntimeError("请在 with PairWriter(path) 上下文中调用 add")
        ids = tuple(ids)
        if any(not isinstance(s, str) or not s for s in ids):
            raise ValueError("峰 ID 必须为非空字符串")
        if len(set(ids)) != len(ids):
            raise ValueError("同一窗口内存在重复峰 ID")
        shape = (len(ids), len(ids))
        pearson = np.asarray(pearson, dtype=np.float64)
        if pearson.shape != shape:
            raise ValueError(f"相关矩阵的形状应为 {shape}")
        # 每个窗口独立提交，中途出错时回滚该窗口已经写入的峰对。
        with self._db:
            self._db.executemany(self._upsert, self._rows(ids, pearson))

    def __exit__(self, exc_type, exc, tb):
        db, self._db = self._db, None
        with self._stack:
            if exc_type is not None:
                return False
            dest = self._tmp / "result"
            opener = gzip.open if self.path.suffix.lower() == ".gz" else open
            query = "SELECT a, b, sp / n, n FROM pairs ORDER BY a, b"
            with opener(dest, "wt", encoding="utf-8", newline="") as out:
                writer = csv.writer(out)
                writer.writerow(["peak1", "peak2", "pearson", "n_windows"])
                for a, b, p, n in db.execute(query):
                    writer.writerow([a, b, "NA" if p is None else p, n])
            # 优先原子发布。若文件系统不支持链接或重命名，则独占创建并复制。
            try:
                if os.name == "nt":
                    os.rename(dest, self.path)
                else:
                    os.link(dest, self.path)
            except FileExistsError:
                raise
            except OSError:
                target = self.path.open("xb")
                try:
                    with target, dest.open("rb") as src:
                        shutil.copyfileobj(src, target)
                except BaseException:
                    self.path.unlink(missing_ok=True)
                    raise
        return False


# -------- 构图、批处理、VGAE 和四项损失 --------
@dataclass
class Window:
    source: int                 # 原始 pkl 列表下标，过滤后不重排此字段
    ids: pd.Index
    x: np.ndarray               # 仅模型输入使用窗口内标准化
    w: np.ndarray               # 逐峰对的 BCE 权重
    neighbors: np.ndarray
    edge_weights: np.ndarray    # 用于输出旧格式的 edgeList
    train: np.ndarray           # 无向边，仅存 i < j
    test: np.ndarray
    false: np.ndarray

    def legacy_graph(self):
        n, k = self.neighbors.shape
        rows = np.repeat(np.arange(n), k)
        cols = self.neighbors.ravel()
        edges = list(zip(rows.tolist(), cols.tolist(), self.edge_weights.ravel().tolist()))
        a = csr_matrix((np.ones(len(rows), dtype=np.int8), (rows, cols)), shape=(n, n))
        return edges, a.maximum(a.T).tocsr()


def prepare_window(frame, distances, source, k, holdout, rng):
    n = len(frame)
    if not frame.index.is_unique or frame.index.hasnans or n <= k:
        raise ValueError("峰 ID 必须非空且唯一，窗口峰数必须大于 k")
    if isinstance(distances, pd.DataFrame):
        if not (distances.index.equals(frame.index) and distances.columns.equals(frame.index)):
            raise ValueError("距离矩阵的行列索引须与峰特征完全一致")
    raw = frame.to_numpy(dtype=np.float64)
    d = np.asarray(distances, dtype=np.float64)
    if raw.shape[1] == 0 or not np.isfinite(raw).all():
        raise ValueError("特征矩阵为空或含 NaN/Inf，请检查拼接时的峰 ID")
    if d.shape != (n, n) or not np.isfinite(d).all() or (d < 0).any():
        raise ValueError("距离矩阵应为有限非负 N×N 矩阵，请检查重复起点和 d^(-0.75)")
    if not np.allclose(d, d.T):
        raise ValueError("距离矩阵不对称")

    # 上游已计算 d^(-0.75) 并将对角线设为 1，不能在这里再次取幂。
    span = float(np.ptp(d))
    scaled = (d - d.min()) / span if span else np.zeros_like(d)
    w = (1 / (1 + scaled)).astype(np.float32)

    # 沿用原始构图顺序，在窗口内再次标准化之前，用原始拼接特征做 KNN。
    dist = cdist(raw, raw, metric="euclidean")
    np.fill_diagonal(dist, np.inf)
    nb = np.argsort(dist, axis=1, kind="stable")[:, :k].copy()
    near = np.take_along_axis(dist, nb, axis=1)
    boundary = near.mean(axis=1, keepdims=True) + near.std(axis=1, keepdims=True)
    ew = np.where(near <= boundary, 1 / (1 + near), 0.)
    # 旧 edgeList2edgeDict 仅使用端点，所以权重为 0 的邻居也属于二值图。
    a = np.zeros((n, n), dtype=bool)
    a[np.arange(n)[:, None], nb] = True
    a = a | a.T
    edges = np.argwhere(np.triu(a, 1))
    nonedges = np.argwhere(np.triu(~a, 1))
    n_test = int(len(edges) * holdout)
    if len(nonedges) < max(1, n_test):
        raise ValueError("原图非边不足，无法抽样。请减小 k 或提高 min-peaks")
    rng.shuffle(edges)
    test = edges[:n_test].copy()
    train = edges[n_test:].copy()
    false = nonedges[rng.choice(len(nonedges), size=n_test, replace=False)]
    x = (raw - raw.mean(axis=0)) / (raw.std(axis=0) + 1e-4)
    return Window(source, frame.index.copy(), x.astype(np.float32), w, nb, ew,
                  train, test, false)


def load_windows(root: Path, cell: int, cfg, schema=None):
    """只加载可信来源的 pickle。每个窗口的随机划分固定，重载推理时可重建。"""
    with (root / f"{cell}_windows.pkl").open("rb") as f:
        frames = pickle.load(f)
    with (root / f"{cell}_distances.pkl").open("rb") as f:
        distances = pickle.load(f)
    if len(frames) != len(distances):
        raise ValueError(f"细胞类型 {cell} 的窗口数与距离矩阵数不相等")
    out = []
    for source, (frame, d) in enumerate(zip(frames, distances)):
        if not isinstance(frame, pd.DataFrame):
            raise TypeError(f"细胞类型 {cell}，窗口 {source} 应为 pandas.DataFrame")
        if len(frame) < cfg["min_peaks"]:
            continue
        columns = [str(c) for c in frame.columns]
        if schema is None:
            schema = columns
        if columns != schema:
            raise ValueError(f"细胞类型 {cell}，窗口 {source} 特征列数、列名或顺序不同")
        rng = np.random.default_rng([cfg["seed"], cell, source])
        try:
            out.append(prepare_window(frame, d, source, cfg["k"], cfg["holdout"], rng))
        except (ValueError, TypeError) as e:
            raise ValueError(f"细胞类型 {cell}，窗口 {source}，{e}") from e
    if not out:
        raise ValueError(f"细胞类型 {cell} 没有满足 min-peaks={cfg['min_peaks']} 的窗口")
    print(f"cell={cell}  retained={len(out)}/{len(frames)}  features={len(schema)}", flush=True)
    return out, schema


def batches(windows, order, batch_size, pair_budget):
    """限制批内补齐后的 B×N×N 元素数；过大的单窗独立处理。"""
    current, max_n = [], 0
    for i in order:
        n = len(windows[i].ids)
        if current and (len(current) >= batch_size or
                        (len(current) + 1) * max(max_n, n)**2 > pair_budget):
            yield current
            current, max_n = [], 0
        current.append(windows[i])
        max_n = max(max_n, n)
    if current:
        yield current


def collate(windows, device, rng=None):
    """在批次维堆叠独立图，填充节点、填充边不参与卷积或任一损失。"""
    b = len(windows)
    width = max(len(v.ids) for v in windows)
    x = np.zeros((b, width, windows[0].x.shape[1]), dtype=np.float32)
    target = np.zeros((b, width, width), dtype=np.float32)
    weight = np.zeros_like(target)
    mask = np.zeros((b, width), dtype=bool)
    if rng is not None:
        max_edges = max(len(v.train) for v in windows)
        pairs = np.zeros((b, max_edges, 4), dtype=np.int64)
        valid = np.zeros((b, max_edges), dtype=bool)
    for t, v in enumerate(windows):
        n = len(v.ids)
        mask[t, :n] = True
        x[t, :n] = v.x
        a = target[t, :n, :n]
        i, j = v.train.T
        a[i, j] = a[j, i] = 1.
        np.fill_diagonal(a, 1.)
        weight[t, :n, :n] = v.w
        if rng is not None:
            # 训练图非边，按无向对有放回抽样。每个 epoch 重新抽一次。
            zeros = np.argwhere(np.triu(a == 0, 1))
            m = len(i)
            pairs[t, :m, :2] = v.train
            pairs[t, :m, 2:] = zeros[rng.integers(len(zeros), size=m)]
            valid[t, :m] = True
    data = dict(x=x, target=target, weight=weight, mask=mask)
    if rng is not None:
        data.update(pairs=pairs, valid=valid)
    data = {k: torch.from_numpy(v).to(device) for k, v in data.items()}
    # 对每个图分别计算 D^(-1/2) (A+I) D^(-1/2)。
    degree = data["target"].sum(-1).clamp_min(1).rsqrt()
    data["adj"] = data["target"] * degree[:, :, None] * degree[:, None, :]
    return data


class SharedVGAE(nn.Module):
    """两个输出分支分别给出均值和方差参数。每个批次只有一套可训练参数。"""
    def __init__(self, features, cfg):
        super().__init__()
        hidden, latent = cfg["hidden"], cfg["latent"]
        self.math_mode = cfg["math_mode"]
        self.gc1 = nn.Linear(features, hidden, bias=False)
        self.gc_mu = nn.Linear(hidden, latent, bias=False)
        self.gc_logvar = nn.Linear(hidden, latent, bias=False)
        for layer in (self.gc1, self.gc_mu, self.gc_logvar):
            nn.init.xavier_uniform_(layer.weight)
        self.feature_decoder = nn.Sequential(
            nn.Linear(latent, latent), nn.ReLU(), nn.Linear(latent, features)
        )

    def forward(self, x, adj):
        h = F.relu(torch.bmm(adj, self.gc1(x)))
        mu = torch.bmm(adj, self.gc_mu(h))
        # At inference the posterior mean is the embedding. Skip both
        # reconstruction paths, sampling and variance estimation entirely.
        if not self.training:
            return {"z": mu}
        logvar = torch.bmm(adj, self.gc_logvar(h))
        scale = logvar if self.math_mode == "legacy" else 0.5 * logvar
        z = mu + torch.randn_like(mu) * scale.exp()
        # Preserve the original ordering of the two training losses so the
        # gradients accumulate in the same floating-point order as before.
        logits = torch.bmm(z, z.transpose(1, 2))
        return dict(z=z, mu=mu, logvar=logvar, logits=logits, x_hat=self.feature_decoder(z))


def window_losses(out, batch, cfg):
    """每项返回 [B]，先按各自有效节点/峰对归一化，最后由调用处等权平均。"""
    target, mask = batch["target"], batch["mask"]
    n = mask.sum(1).float()
    # Inner products serve only the graph reconstruction loss during training.
    z = out["z"]
    logits = out["logits"]
    if cfg["math_mode"] == "legacy":
        prob = logits.clamp(-10., 10.).clamp(1e-7, 1. - 1e-7)
        bce = -(target * (prob + 1e-15).log() + (1-target) * (1-prob + 1e-15).log())
    else:
        bce = F.binary_cross_entropy_with_logits(logits, target, reduction="none")
    graph = (bce * batch["weight"]).sum((1, 2)) / n.square()
    features = (out["x_hat"] - batch["x"]).square().mean(-1)
    features = (features * mask).sum(1) / n
    mu, lv = out["mu"], out["logvar"]
    kl = -0.5 * ((1 + lv - mu.square() - lv.exp()).sum(-1) * mask).sum(1) / n
    i, j, u, v = batch["pairs"].unbind(-1)
    row = torch.arange(z.shape[0], device=z.device)[:, None]
    pos = (z[row, i] - z[row, j]).square().sum(-1)
    neg = torch.linalg.vector_norm(z[row, u] - z[row, v], dim=-1)
    neg = F.relu(cfg["margin"] - neg).square()
    valid = batch["valid"]
    contrast = ((pos + neg) * valid).sum(1) / (2 * valid.sum(1) + 1e-6)
    total = cfg["q"]*graph + cfg["p"]*features + cfg["g"]*kl + cfg["h"]*contrast
    return dict(total=total, graph=graph, feature=features, kl=kl, contrast=contrast)


# -------- 独立训练、推理和输出 --------
def arguments(argv=None):
    def submitted_path(value):
        if not value.strip():
            raise argparse.ArgumentTypeError("路径不能为空，请检查提交脚本中的路径变量")
        return Path(value).expanduser()

    ap = argparse.ArgumentParser(description="每个细胞类型各自训练一个 VGAE，同一类型的窗口共享模型。")
    ap.add_argument("--data-dir", type=submitted_path, required=True, help="存放 *_windows.pkl 和 *_distances.pkl 的目录")
    ap.add_argument("--output-dir", type=submitted_path, required=True, help="本次任务的输出目录，需要新目录或空目录")
    ap.add_argument("--cell-types", nargs="+", help="训练默认 all。也可指定 0 或 0 1 2 等编号")
    modes = ap.add_mutually_exclusive_group()
    modes.add_argument("--train-only", action="store_true", help="仅训练并保存权重")
    modes.add_argument("--checkpoint", type=submitted_path, help="只加载权重推理，模型和构图参数以检查点为准")
    ap.add_argument("--merge-pairs", action=argparse.BooleanOptionalAction, default=None,
                    help="默认合并重叠窗口的 Pearson 得分，--no-merge-pairs 仅保留逐窗结果")
    ap.add_argument("--pairs-only", action="store_true", help="合并峰对，不保留大型逐窗口结果 pkl")
    ap.add_argument("--device", default="auto", help="auto、cpu、cuda、cuda:0 等")
    ap.add_argument("--threads", type=int, default=2, help="PyTorch CPU 线程数")
    ap.add_argument("--seed", type=int, default=4500)
    ap.add_argument("--epochs", type=int, default=5000, help="每轮遍历全部训练窗口")
    ap.add_argument("--patience", type=int, default=50, help="连续多少轮平均训练损失未改善后停止，0 表示关闭")
    ap.add_argument("--batch-size", type=int, default=32, help="每批最多的窗口数")
    ap.add_argument("--pair-budget", type=int, default=2000000, help="自动缩小批次的 B*N*N 阈值")
    ap.add_argument("--min-peaks", type=int, default=31)
    ap.add_argument("--k", type=int, default=10)
    ap.add_argument("--holdout", type=float, default=0.2, help="诊断掩边比例。设为 0 则不掩边")
    ap.add_argument("--hidden", type=int, default=64)
    ap.add_argument("--latent", type=int, default=32)
    ap.add_argument("--lr", type=float, default=1e-3)
    ap.add_argument("--margin", type=float, default=2.)
    for name, desc in [('p', '特征重构'), ('q', '距离加权图重构'), ('h', '对比损失'), ('g', 'KL')]:
        ap.add_argument("--" + name, type=float, default=1., help=desc+"的系数")
    ap.add_argument("--math-mode", choices=["legacy", "standard"], default="legacy",
                    help="legacy 沿用原采样及截断内积；standard 使用标准差 exp(logvar/2) 和 sigmoid 解码")
    args = ap.parse_args(argv)
    for key in ("epochs", "batch_size", "pair_budget", "min_peaks", "k", "threads", "hidden"):
        if getattr(args, key) < 1:
            ap.error(f"{key} 必须为正整数")
    if args.latent < 2 or args.min_peaks <= args.k or args.patience < 0:
        ap.error("需 latent >= 2, min-peaks > k, patience >= 0")
    if not 0 <= args.holdout < 1 or not 0 <= args.seed < 2**32:
        ap.error("holdout 需在 [0,1) 内，seed 需在 [0,2^32) 内")
    if not np.isfinite(args.lr) or args.lr <= 0:
        ap.error("lr 必须是有限正数")
    coeffs = np.array([args.p, args.q, args.h, args.g, args.margin])
    if not np.isfinite(coeffs).all() or min(coeffs) < 0 or not any(coeffs[:4]):
        ap.error("各项权重和 margin 应为有限非负数，损失权重不得全为 0")
    if args.train_only and (args.pairs_only or args.merge_pairs):
        ap.error("--train-only 与预测输出选项不能同时使用")
    if args.pairs_only and args.merge_pairs is False:
        ap.error("--pairs-only 与 --no-merge-pairs 不能同时使用")
    if args.merge_pairs is None:
        args.merge_pairs = not args.train_only
    if not args.data_dir.is_dir():
        ap.error(f"输入目录不存在 {args.data_dir}")
    if args.checkpoint is not None and not args.checkpoint.is_file():
        ap.error(f"检查点文件不存在 {args.checkpoint}")
    return args


def resolve_cells(root, requested):
    if requested == ["all"]:
        cells = sorted(int(p.name.split("_")[0]) for p in root.glob("*_windows.pkl")
                       if p.name.split("_")[0].isdigit())
    else:
        cells = [int(i) for i in requested]
    if not cells or min(cells) < 0 or len(cells) != len(set(cells)):
        raise ValueError("未找到窗口文件，或细胞类型编号有误/重复")
    for i in cells:
        for suffix in ("windows", "distances"):
            path = root / f"{i}_{suffix}.pkl"
            if not path.is_file():
                raise FileNotFoundError(path)
    return cells


def from_disk(path):
    state = torch.load(path, map_location="cpu", weights_only=True)
    if state.get("format") != "PctsNet-shared-1":
        raise ValueError("请选择本程序生成的 model_*.pt")
    if len(state.get("cells", [])) != 1:
        raise ValueError("只支持单个细胞类型训练出的检查点，不能使用多类型联合模型")
    return state


def publish(tmp, path):
    try:
        tmp.replace(path)
    except OSError as exc:
        # Windows 部分虚拟文件系统不支持 rename。其余错误（如权限）仍直接抛出。
        if getattr(exc, "winerror", None) != 650:
            raise
        shutil.copyfile(tmp, path)
        tmp.unlink()


def save_checkpoint(path, state):
    tmp = path.with_suffix(".pt.tmp")
    torch.save(state, tmp)
    publish(tmp, path)


def train(model, windows, cfg, args, device, path, cell, schema):
    """每个细胞类型独立初始化 Adam 和早停记录。同一类型的窗口共同更新这个模型。"""
    opt = torch.optim.Adam(model.parameters(), lr=cfg["lr"])
    rng = np.random.default_rng(cfg["seed"])
    best, stale = float("inf"), 0
    names = ["total", "graph", "feature", "kl", "contrast"]
    with path.with_name(f"history_{cell}.csv").open(
            "x", newline="", encoding="utf-8") as f:
        log = csv.writer(f)
        log.writerow(["epoch", "steps", "windows", *names, "best"])
        for epoch in range(1, cfg["epochs"] + 1):
            model.train()
            sums = torch.zeros(len(names), device=device, dtype=torch.float64)
            seen = steps = 0
            order = rng.permutation(len(windows))
            for group in batches(windows, order, args.batch_size, args.pair_budget):
                data = collate(group, device, rng)
                opt.zero_grad(set_to_none=True)
                out = model(data["x"], data["adj"])
                terms = window_losses(out, data, cfg)
                loss = terms["total"].mean()
                if not torch.isfinite(loss):
                    raise FloatingPointError(f"第 {epoch} 轮损失非有限，窗口 {[w.source for w in group]}")
                loss.backward()
                # 仅检查梯度，max_norm=inf 不改变有限梯度。
                torch.nn.utils.clip_grad_norm_(model.parameters(), float("inf"), error_if_nonfinite=True)
                opt.step()
                with torch.no_grad():
                    sums += torch.stack([terms[name].sum() for name in names]).double()
                seen += len(group)
                steps += 1
                del terms, out, loss, data
            if seen != len(windows):
                raise RuntimeError("本轮未处理所有窗口")
            averages = (sums / seen).tolist()
            improved = averages[0] < best
            if improved:
                best, stale = averages[0], 0
                save_checkpoint(path, dict(format="PctsNet-shared-1", model=model.state_dict(),
                                           config=cfg, schema=schema, cells=[cell],
                                           epoch=epoch, train_loss=best))
            else:
                stale += 1
            log.writerow([epoch, steps, seen, *averages, int(improved)])
            f.flush()
            print(f"epoch={epoch}  steps={steps}  windows={seen}  "
                  f"train_loss={averages[0]:.6f}  best={best:.6f}", flush=True)
            if cfg["patience"] and stale >= cfg["patience"]:
                print(f"连续 {stale} 轮平均训练损失未改善，提前停止。")
                break
    saved = from_disk(path)
    model.load_state_dict(saved["model"])
    print(f"已恢复第 {saved['epoch']} 轮权重，模型文件 {path}", flush=True)


def internal_metrics(pearson, graph):
    """Pearson-based diagnostics on held-out KNN edges, without experimental labels."""
    m = len(graph.test)
    if not m:
        return float("nan"), float("nan")
    i, j = np.vstack([graph.test, graph.false]).T
    scores = pearson[i, j]
    if not np.isfinite(scores).all():
        # Preserve the same held-out set, even if a constant vector makes
        # these diagnostics undefined.
        return float("nan"), float("nan")
    labels = np.repeat([1, 0], m)
    return float(roc_auc_score(labels, scores)), float(average_precision_score(labels, scores))


def save_pickle(path, values):
    tmp = path.with_suffix(".pkl.tmp")
    with tmp.open("xb") as f:
        pickle.dump(values, f, protocol=pickle.HIGHEST_PROTOCOL)
    publish(tmp, path)


@torch.no_grad()
def predict(model, windows, cell, args, device):
    """Compute Pearson correlations between peak vectors in each input window."""
    model.eval()
    root = args.output_dir
    results = []
    merge = args.merge_pairs or args.pairs_only
    ctx = PairWriter(root / f"pairs_{cell}.csv.gz") if merge else nullcontext()
    count = 0
    with ctx as writer, (root / f"metrics_{cell}.csv").open("x", newline="", encoding="utf-8") as f:
        log = csv.writer(f)
        log.writerow(["index", "pearson_roc_auc", "pearson_ap", "source_index", "n_peaks", "n_test", "undefined_pearson"])
        for group in batches(windows, range(len(windows)), args.batch_size, args.pair_budget):
            data = collate(group, device)
            embeddings = model(data["x"], data["adj"])["z"].cpu().numpy()
            for t, graph in enumerate(group):
                n = len(graph.ids)
                z = embeddings[t, :n].copy()
                if not np.isfinite(z).all():
                    raise FloatingPointError(f"窗口 {graph.source} 推理结果非有限")
                embed = pd.DataFrame(z, index=graph.ids)
                pearson = embed.T.corr(method="pearson")
                scores = pearson.to_numpy()
                roc, ap = internal_metrics(scores, graph)
                undefined = int(np.triu(np.isnan(scores), 1).sum())
                log.writerow([count, roc, ap, graph.source, n, len(graph.test), undefined])
                if writer is not None:
                    writer.add([str(v) for v in graph.ids], scores)
                if not args.pairs_only:
                    edge_list, adj = graph.legacy_graph()
                    results.append((embed, pearson, edge_list, adj, roc, ap))
                count += 1
            del data, embeddings
    if not args.pairs_only:
        save_pickle(root / f"results_{cell}.pkl", results)
    print(f"cell={cell}  predicted_windows={count}  output={root}", flush=True)


def run_one_cell_type(cell, args, device, saved=None):
    """一次只接受一个细胞类型编号，返回后不向下一类型传递模型、优化器或窗口。"""
    if saved is not None and saved["cells"] != [cell]:
        raise ValueError(f"检查点与当前细胞类型 {cell} 不匹配")
    if saved is None:
        keys = ("seed", "epochs", "patience", "min_peaks", "k", "holdout", "hidden",
                "latent", "lr", "margin", "p", "q", "h", "g", "math_mode", "batch_size", "pair_budget")
        cfg = {key: getattr(args, key) for key in keys}
        schema = None
    else:
        cfg, schema = saved["config"], saved["schema"]
    # 每种类型均从指定种子独立开始，单独跑和依次跑的初始条件一致。
    random.seed(cfg["seed"])
    np.random.seed(cfg["seed"])
    torch.manual_seed(cfg["seed"])
    if device.type == "cuda":
        torch.cuda.manual_seed_all(cfg["seed"])
    windows, schema = load_windows(args.data_dir, cell, cfg, schema)
    record = dict(config=cfg, cells=[cell], features=len(schema), device=str(device),
                  interaction_score="pearson", diagnostic_reference="held-out KNN edges",
                  windows={str(cell): len(windows)},
                  input=args.data_dir.name, checkpoint=args.checkpoint.name if saved else None,
                  versions=dict(torch=str(torch.__version__), numpy=np.__version__,
                                pandas=pd.__version__, scipy=scipy.__version__))
    (args.output_dir / f"config_{cell}.json").write_text(
        json.dumps(record, ensure_ascii=False, indent=2), encoding="utf-8")
    # 关键位置：每个类型只创建一次网络。窗口批次循环在 train() 内部。
    model = SharedVGAE(len(schema), cfg).to(device)
    if saved is None:
        path = args.output_dir / f"model_{cell}.pt"
        train(model, windows, cfg, args, device, path, cell, schema)
    else:
        model.load_state_dict(saved["model"])
    if not args.train_only:
        predict(model, windows, cell, args, device)


def main(argv=None):
    args = arguments(argv)
    torch.set_num_threads(args.threads)
    device = torch.device(("cuda" if torch.cuda.is_available() else "cpu")
                          if args.device == "auto" else args.device)
    if device.type not in ("cpu", "cuda") or (device.type == "cuda" and not torch.cuda.is_available()):
        raise ValueError("需要可用的 CPU 或 CUDA 设备")
    saved = from_disk(args.checkpoint) if args.checkpoint else None
    requested = args.cell_types
    if requested is None:
        requested = [str(saved["cells"][0])] if saved else ["all"]
    cells = resolve_cells(args.data_dir, requested)
    if saved and cells != saved["cells"]:
        raise ValueError("检查点与指定的细胞类型不匹配，请使用该类型自己的 model_编号.pt")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    if any(args.output_dir.iterdir()):
        raise FileExistsError(f"输出目录非空，避免覆盖已有实验，请换新目录 {args.output_dir}")
    print(f"device={device}  cells={cells}  mode={'predict' if saved else 'train'}", flush=True)
    for cell in cells:
        print(f"\n===== 细胞类型 {cell} =====", flush=True)
        run_one_cell_type(cell, args, device, saved)


if __name__ == "__main__":
    main()
