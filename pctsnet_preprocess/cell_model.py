"""PctsNet cell VGAE and Louvain clustering of Signac LSI coordinates."""

import random

import networkx as nx
import numpy as np
import scipy.sparse as sp
import torch
from community import community_louvain
from scipy.spatial.distance import cdist
from sklearn.metrics.pairwise import cosine_similarity
from torch import nn
from torch.nn import functional as F


class CellVGAE(nn.Module):
    """Three bias-free graph convolutions and a two-layer feature decoder."""

    def __init__(self, width):
        super().__init__()
        self.hidden = nn.Parameter(torch.empty(width, 128))
        self.mean = nn.Parameter(torch.empty(128, 64))
        self.log_sd = nn.Parameter(torch.empty(128, 64))
        for weight in (self.hidden, self.mean, self.log_sd):
            nn.init.xavier_uniform_(weight)
        self.features = nn.Sequential(nn.Linear(64, 64), nn.ReLU(), nn.Linear(64, width))

    def forward(self, x, adj):
        hidden = F.relu(torch.sparse.mm(adj, x @ self.hidden))
        mu = torch.sparse.mm(adj, hidden @ self.mean)
        log_sd = torch.sparse.mm(adj, hidden @ self.log_sd)
        z = torch.randn_like(mu) * log_sd.exp() + mu if self.training else mu
        return z, mu, log_sd, self.features(z)


def training_graph(lsi, rng):
    """Build the unweighted cell graph and hold out a fifth of its undirected edges."""
    n = len(lsi)
    if n < 3:
        raise ValueError("Cell clustering requires at least three cells.")
    k = min(10, n - 1)
    # GraphAE.edgeList2edgeDict used every neighbour, including zero-weight
    # entries. The weights had no effect on this binary training adjacency.
    neighbours = np.empty((n, k), dtype=np.int64)
    for i in range(n):
        distances = cdist(lsi[i:i + 1], lsi, "euclidean")[0]
        distances[i] = np.inf
        neighbours[i] = distances.argsort()[:k]
    rows = np.repeat(np.arange(n), k)
    adj = sp.csr_matrix((np.ones(len(rows)), (rows, neighbours.ravel())), shape=(n, n))
    adj = adj.maximum(adj.T)
    upper = sp.triu(adj, k=1, format="coo")
    edges = np.column_stack((upper.row, upper.col))
    order = np.arange(len(edges))
    rng.shuffle(order)
    # The smallest complete graph needs one masked edge for contrastive sampling.
    held_out = max(1, len(edges) // 5)
    test = edges[order[:held_out]]
    train = edges[order[held_out:]]

    # Preserve the original RNG sequence before drawing contrastive negatives.
    # The original test sampler could loop forever on a nearly complete graph.
    edge_set = set(map(tuple, edges.tolist()))
    count = min(held_out, n * (n - 1) // 2 - len(edge_set))
    negatives = set()
    while len(negatives) < count:
        a, b = sorted(rng.randint(0, n, size=2))
        if a != b and (a, b) not in edge_set:
            negatives.add((a, b))
    graph = sp.csr_matrix((np.ones(len(train)), (train[:, 0], train[:, 1])), shape=(n, n))
    return graph + graph.T, test, np.asarray(sorted(negatives), dtype=np.int64).reshape(-1, 2)


def normalized_adjacency(graph, device):
    """Apply symmetric degree normalization to the graph with self loops."""
    with_self = graph + sp.eye(graph.shape[0])
    scale = sp.diags(np.asarray(with_self.sum(axis=1)).ravel() ** -0.5)
    norm = with_self.dot(scale).T.dot(scale).tocoo()
    indices = torch.from_numpy(np.vstack((norm.row, norm.col)).astype(np.int64))
    values = torch.from_numpy(norm.data.astype(np.float32))
    return torch.sparse_coo_tensor(indices, values, norm.shape).to(device)


def sample_negatives(labels, count, rng):
    """Draw ordered non-edges with replacement, excluding the self loops in labels."""
    n = len(labels)
    result = np.empty((count, 2), dtype=np.int64)
    filled = 0
    while filled < count:
        # Draw only as many proposals as still needed, to avoid advancing the
        # RNG past the last accepted pair relative to the scalar sampler.
        candidates = rng.randint(0, n, size=(count - filled, 2))
        accepted = candidates[labels[candidates[:, 0], candidates[:, 1]] == 0]
        result[filled:filled + len(accepted)] = accepted
        filled += len(accepted)
    return result


def ordered_contrast(z, positive, negative):
    """Match the original cell model's edge order and floating-point accumulation."""
    total = 0.0
    for i, j in positive:
        total += torch.norm(z[i] - z[j], p=2).pow(2)
    for i, j in negative:
        total += F.relu(2.0 - torch.norm(z[i] - z[j], p=2)).pow(2)
    return total / (len(positive) + len(negative) + 1e-6)


def train_cells(lsi, seed, device, epochs):
    """Return the final sampled latent vectors, training history, and cell graph split."""
    random.seed(seed)
    rng = np.random.RandomState(seed)
    torch.manual_seed(seed)
    if device.type == "cuda":
        torch.cuda.manual_seed_all(seed)
        torch.backends.cudnn.deterministic = True
        torch.backends.cudnn.benchmark = False
    model = CellVGAE(lsi.shape[1]).to(device)
    optimizer = torch.optim.Adam(model.parameters(), lr=0.01)
    graph, test, test_negative = training_graph(lsi, rng)
    n = len(lsi)
    adj = normalized_adjacency(graph, device)
    data = (lsi - lsi.mean(axis=0)) / (lsi.std(axis=0) + 1e-6)
    x = torch.as_tensor(data, dtype=torch.float32, device=device)
    labels = graph.astype(np.float32).toarray()
    np.fill_diagonal(labels, 1.0)
    target = torch.from_numpy(labels).to(device)
    upper = sp.triu(graph, k=1, format="coo")
    pos = np.column_stack((upper.row, upper.col)).tolist()
    off = n * n - graph.nnz
    weight = torch.tensor(off / graph.nnz, dtype=torch.float32, device=device)
    norm = n * n / (2.0 * off)
    history = []
    nondecreases = 0
    model.train()
    for step in range(1, epochs + 1):
        optimizer.zero_grad()
        z, mu, log_sd, x_hat = model(x, adj)
        negatives = sample_negatives(labels, len(pos), rng)
        graph_loss = norm * F.binary_cross_entropy_with_logits(z @ z.T, target, pos_weight=weight)
        feature_loss = F.mse_loss(x_hat, x)
        kl = -0.5 / n * (1 + 2 * log_sd - mu.square() - log_sd.exp().square()).sum(1).mean()
        # A batched reduction can change the sampled embedding and the final
        # Louvain partition even with identical inputs, seed and device.
        contrast = ordered_contrast(z, pos, negatives.tolist())
        loss = graph_loss + 0.5 * feature_loss + 2.0 * kl + 0.6 * contrast
        value = loss.item()
        if not np.isfinite(value):
            raise FloatingPointError(f"Nonfinite cell VGAE loss at epoch {step}")
        loss.backward()
        optimizer.step()
        # GraphAE.checkStop counts cumulative, not necessarily consecutive,
        # epochs without a decrease relative to the preceding training loss.
        if history and value >= history[-1][1]:
            nondecreases += 1
        history.append((step, value, graph_loss.item(), feature_loss.item(), kl.item(), contrast.item()))
        if step == 1 or step % 25 == 0:
            print(f"Cell VGAE epoch {step}/{epochs}, loss={value:.6g}", flush=True)
        if nondecreases > 50:
            break
    # Original GraphAE.run returns the last training sample, not the posterior mean.
    return z.detach().cpu().numpy(), history, test, test_negative


def cluster_cells(embedding, seed, resolution):
    """Cluster the nonnegative cosine graph, keeping the original ordering of cells."""
    similarity = cosine_similarity(embedding)
    np.maximum(similarity, 0, out=similarity)
    graph = nx.from_numpy_array(similarity)
    partition = community_louvain.best_partition(
        graph, weight="weight", resolution=resolution, random_state=seed
    )
    ordered = [partition[i] for i in range(len(embedding))]
    return np.unique(ordered, return_inverse=True)[1].reshape(-1)
