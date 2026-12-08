"""Two models that answer with points on circles, trained against the nearest equivalent target.

Each output coordinate is a vector (a, b) read as the angle atan2(b, a); the loss is the squared distance from
the outputs to the unit vectors of the nearest orbit member, min over the orbit. The linear model alternates
assigning that member and solving ridge regression in closed form; the network is a small MLP trained by Adam
on the same loss, its gradient flowing through the assigned member. numpy throughout: no framework is needed at
this size, and every line stays under the gate's tests.
"""

import itertools
from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray

from learn.circle import Floats

TAU = 2 * np.pi


@dataclass(frozen=True)
class Fit:
    """Training settings."""

    batch: int = 256
    epochs: int = 30
    hidden: int = 64
    patience: int = 5
    rate: float = 1e-3
    ridge: float = 1.0
    rounds: int = 10
    seed: int = 0
    decay: float = 1e-4


def units(orbits: Floats) -> Floats:
    """Orbit positions (n, M, k) as unit vectors (n, M, 2k): cos and sin of each coordinate, interleaved."""
    angle = TAU * orbits
    return np.stack([np.cos(angle), np.sin(angle)], axis=3).reshape(*orbits.shape[:2], -1)


def angles(out: Floats) -> Floats:
    """Outputs (n, 2k) as positions (n, k) in [0, 1)."""
    pairs = out.reshape(len(out), -1, 2)
    return np.asarray(np.arctan2(pairs[..., 1], pairs[..., 0]) / TAU % 1.0, dtype=np.float64)


def assign(out: Floats, targets: Floats, mask: NDArray[np.bool_]) -> Floats:
    """Per curve, the unit-vector target (2k,) of the orbit member nearest the outputs."""
    d = np.where(mask, ((out[:, None, :] - targets) ** 2).sum(axis=2), np.inf)
    return targets[np.arange(len(out)), d.argmin(axis=1)]


def standardise(train: Floats, *others: Floats) -> list[Floats]:
    """Columns centred and scaled by the training set's statistics; a constant column stays zero."""
    mean, std = train.mean(axis=0), train.std(axis=0)
    std = np.where(std > 0, std, 1.0)
    return [(x - mean) / std for x in (train, *others)]


def linear(
    x: Floats,
    orbits: Floats,
    mask: NDArray[np.bool_],
    fit: Fit,
) -> Floats:
    """Ridge weights (d + 1, 2k), bias last, by alternating assignment and closed-form solve."""
    targets = units(orbits)
    rng = np.random.default_rng(fit.seed)
    pick = rng.integers(0, mask.sum(axis=1))
    goal = targets[np.arange(len(x)), pick]
    xb = np.hstack([x, np.ones((len(x), 1))])
    gram = xb.T @ xb + fit.ridge * np.eye(xb.shape[1])
    weights = np.zeros((xb.shape[1], goal.shape[1]))
    for _ in range(fit.rounds):
        weights = np.linalg.solve(gram, xb.T @ goal)
        goal = assign(xb @ weights, targets, mask)
    return weights


def apply_linear(weights: Floats, x: Floats) -> Floats:
    """The linear model's outputs."""
    return np.asarray(np.hstack([x, np.ones((len(x), 1))]) @ weights, dtype=np.float64)


type Layers = list[tuple[Floats, Floats]]


def init(sizes: list[int], seed: int) -> Layers:
    """He-initialised layers for the given widths."""
    rng = np.random.default_rng(seed)
    return [(rng.normal(0, np.sqrt(2 / m), (m, n)), np.zeros(n)) for m, n in itertools.pairwise(sizes)]


def forward(layers: Layers, x: Floats) -> list[Floats]:
    """Every layer's activation, the input first and the (linear) output last; ReLU between."""
    acts = [x]
    for i, (w, b) in enumerate(layers):
        z = acts[-1] @ w + b
        acts.append(z if i == len(layers) - 1 else np.maximum(z, 0))
    return acts


def backward(layers: Layers, acts: list[Floats], grad: Floats) -> Layers:
    """Gradients of the loss for every layer, from the gradient at the output."""
    grads: Layers = []
    for i in range(len(layers) - 1, -1, -1):
        w, _ = layers[i]
        grads.append((acts[i].T @ grad, grad.sum(axis=0)))
        grad = (grad @ w.T) * (acts[i] > 0)
    return grads[::-1]


def loss_and_grad(layers: Layers, x: Floats, targets: Floats, mask: NDArray[np.bool_]) -> tuple[float, Layers]:
    """Mean nearest-member squared distance over the batch, and its gradient."""
    acts = forward(layers, x)
    out = acts[-1]
    diff = out - assign(out, targets, mask)
    return float((diff**2).sum(axis=1).mean()), backward(layers, acts, 2 * diff / len(x))


def mlp(
    data: tuple[Floats, Floats, NDArray[np.bool_]],
    held: tuple[Floats, Floats, NDArray[np.bool_]],
    fit: Fit,
) -> Layers:
    """The MLP of two hidden layers trained by Adam; the epoch with the least held-out loss is kept."""
    x, orbits, mask = data
    targets, held_targets = units(orbits), units(held[1])
    layers = init([x.shape[1], fit.hidden, fit.hidden, targets.shape[2]], fit.seed)
    moments = [(np.zeros_like(w), np.zeros_like(b), np.zeros_like(w), np.zeros_like(b)) for w, b in layers]
    rng = np.random.default_rng(fit.seed)
    best, kept, waited, step = np.inf, layers, 0, 0
    for _ in range(fit.epochs):
        order = rng.permutation(len(x))
        for start in range(0, len(x), fit.batch):
            rows = order[start : start + fit.batch]
            _, grads = loss_and_grad(layers, x[rows], targets[rows], mask[rows])
            step += 1
            layers, moments = adam(layers, grads, moments, step, fit)
        held_loss, _ = loss_and_grad(layers, held[0], held_targets, held[2])
        if held_loss < best:
            best, kept, waited = held_loss, layers, 0
        else:
            waited += 1
        if waited >= fit.patience:
            break
    return kept


def adam(
    layers: Layers,
    grads: Layers,
    moments: list[tuple[Floats, Floats, Floats, Floats]],
    step: int,
    fit: Fit,
) -> tuple[Layers, list[tuple[Floats, Floats, Floats, Floats]]]:
    """One Adam step with decoupled weight decay on the weights (not the biases)."""
    b1, b2, eps = 0.9, 0.999, 1e-8
    new_layers: Layers = []
    new_moments = []
    c1, c2 = 1 - b1**step, 1 - b2**step
    for (w, b), (gw, gb), (mw0, mb0, vw0, vb0) in zip(layers, grads, moments, strict=True):
        mw, mb = b1 * mw0 + (1 - b1) * gw, b1 * mb0 + (1 - b1) * gb
        vw, vb = b2 * vw0 + (1 - b2) * gw**2, b2 * vb0 + (1 - b2) * gb**2
        new_layers.append(
            (
                w - fit.rate * (mw / c1 / (np.sqrt(vw / c2) + eps) + fit.decay * w),
                b - fit.rate * (mb / c1 / (np.sqrt(vb / c2) + eps)),
            ),
        )
        new_moments.append((mw, mb, vw, vb))
    return new_layers, new_moments


def apply_mlp(layers: Layers, x: Floats) -> Floats:
    """The MLP's outputs."""
    return forward(layers, x)[-1]
