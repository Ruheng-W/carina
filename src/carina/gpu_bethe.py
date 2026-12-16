"""Optional CUDA GPU-accelerated batched Weighted Bethe-Hessian spectral rank solver.

Standalone batched spectral module inspired by CARINA's weighted Bethe-Hessian spectral rank:
    H_ii(beta) = 1 + sum_{j != i} theta_ij^2 / (1 - theta_ij^2)
    H_ij(beta) = -theta_ij / (1 - theta_ij^2),   theta_ij = tanh(beta * J_ij)
with inverse temperature beta_c calibrated by bisection on (1 / n) sum_{i != j} theta_ij^2 = 1.

Filters out ferromagnetic (all-same-sign) mean modes by requiring each phase-splitting
eigenvector below the bulk edge to split nodes into two nontrivial groups (>= 2 nodes per
sign) with genuinely negative mean cross-cut coupling (< -0.25 by default), returning K_loc = 1 on
haploid all-agreeing matrices and K_loc in {2..6} on diploid/polyploid coupling matrices.

Note: This module is a standalone batched CPU/CUDA solver for downstream or custom
spectral-phasing workflows; `carina_core` executes its built-in OpenMP C++ eigensolver.
"""

from __future__ import annotations

import numpy as np


def _calibrate_beta_cpu(J: np.ndarray, n_bisect: int = 36) -> float:
    """Bisection solving (1 / n) * sum_{i != j} tanh(beta * J_ij)^2 = 1."""
    n = J.shape[0]
    if n < 2:
        return 1.0
    abs_J = np.abs(J)
    np.fill_diagonal(abs_J, 0.0)
    max_j = float(abs_J.max())
    if max_j <= 1e-12:
        return 1.0
    lo = 0.0
    hi = min(50.0, 6.0 / max_j)
    for _ in range(12):
        th = np.tanh(hi * abs_J)
        if float((th * th).sum()) / n >= 1.0 or hi >= 1e4:
            break
        hi *= 2.0
    for _ in range(n_bisect):
        mid = 0.5 * (lo + hi)
        th = np.tanh(mid * abs_J)
        val = float((th * th).sum()) / n
        if val < 1.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def build_bethe_hessian_cpu(J: np.ndarray, beta: float | None = None) -> tuple[np.ndarray, float]:
    """Construct the weighted Bethe-Hessian matrix on CPU (float64)."""
    J = np.asarray(J, dtype=np.float64).copy()
    np.fill_diagonal(J, 0.0)
    if beta is None:
        beta = _calibrate_beta_cpu(J)
    th = np.tanh(beta * J)
    np.fill_diagonal(th, 0.0)
    th = np.clip(th, -0.96, 0.96)
    denom = 1.0 - th * th
    H = -(th / denom)
    diag = 1.0 + ((th * th) / denom).sum(axis=1)
    np.fill_diagonal(H, diag)
    return H, float(beta)


def _count_phase_modes_cpu(
    J: np.ndarray,
    evals: np.ndarray,
    evecs: np.ndarray,
    bulk_margin: float = -0.05,
    cross_cut_thr: float = -0.25,
) -> int:
    """Count negative eigenvalues whose eigenvectors represent genuine anti-correlated phase splits."""
    n = J.shape[0]
    n_modes = 0
    for m in range(min(n, 8)):
        if evals[m] >= bulk_margin:
            break
        v = evecs[:, m]
        pos = v >= 0.0
        neg = ~pos
        n_pos = int(pos.sum())
        n_neg = int(neg.sum())
        if n_pos < 2 or n_neg < 2:
            continue  # ferromagnetic mean mode (all-same-sign) -> NOT a phase split!
        cross = J[np.ix_(pos, neg)]
        if cross.size > 0 and float(cross.mean()) < cross_cut_thr:
            n_modes += 1
    return max(1, min(6, 1 + n_modes))


def bethe_hessian_spectral_rank(
    J: np.ndarray,
    beta: float | None = None,
    bulk_margin: float = -0.05,
    cross_cut_thr: float = -0.25,
) -> tuple[int, np.ndarray, float]:
    """Compute local allelic rank K_loc in {1..6} on CPU, filtering ferromagnetic mean modes."""
    J_arr = np.asarray(J, dtype=np.float64).copy()
    np.fill_diagonal(J_arr, 0.0)
    H, beta_used = build_bethe_hessian_cpu(J_arr, beta=beta)
    evals, evecs = np.linalg.eigh(H)
    k_loc = _count_phase_modes_cpu(J_arr, evals, evecs, bulk_margin=bulk_margin, cross_cut_thr=cross_cut_thr)
    return k_loc, evals, beta_used


def bethe_hessian_spectral_rank_batch(
    J_batch: np.ndarray,
    betas: np.ndarray | None = None,
    bulk_margin: float = -0.05,
    cross_cut_thr: float = -0.25,
    device: str = "auto",
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Batched Weighted Bethe-Hessian eigensolver (CPU or CUDA GPU) with exact parity."""
    J_arr = np.asarray(J_batch, dtype=np.float64)
    if J_arr.ndim != 3 or J_arr.shape[1] != J_arr.shape[2]:
        raise ValueError(f"Expected J_batch shape (B, N, N), got {J_arr.shape}")
    B, N, _ = J_arr.shape

    use_cuda = False
    torch = None
    if device in ("auto", "cuda"):
        try:
            import torch as _torch

            if _torch.cuda.is_available():
                torch = _torch
                use_cuda = True
            elif device == "cuda":
                raise RuntimeError("CUDA requested but torch.cuda.is_available() is False.")
        except ImportError:
            if device == "cuda":
                raise RuntimeError("CUDA requested but PyTorch is not installed.")

    if not use_cuda:
        k_locs = np.empty(B, dtype=np.int64)
        evals = np.empty((B, N), dtype=np.float64)
        betas_used = np.empty(B, dtype=np.float64)
        for b in range(B):
            bv = None if betas is None else float(betas[b])
            kl, ev, bu = bethe_hessian_spectral_rank(
                J_arr[b], beta=bv, bulk_margin=bulk_margin, cross_cut_thr=cross_cut_thr
            )
            k_locs[b] = kl
            evals[b] = ev
            betas_used[b] = bu
        return k_locs, evals, betas_used

    assert torch is not None
    dev = torch.device("cuda")
    Jt = torch.as_tensor(J_arr, dtype=torch.float64, device=dev)
    eye_mask = torch.eye(N, dtype=torch.bool, device=dev).unsqueeze(0)
    Jt = Jt.masked_fill(eye_mask, 0.0)

    if betas is None:
        abs_J = Jt.abs()
        max_j_raw = abs_J.amax(dim=(1, 2))
        is_zero = max_j_raw <= 1e-12
        max_j = max_j_raw.clamp(min=1e-12)
        lo = torch.zeros(B, dtype=torch.float64, device=dev)
        hi = torch.clamp(6.0 / max_j, max=50.0)
        for _ in range(12):
            th = torch.tanh(hi.view(B, 1, 1) * abs_J)
            val = (th * th).sum(dim=(1, 2)) / float(N)
            hi = torch.where((val < 1.0) & (hi < 1e4), hi * 2.0, hi)
        for _ in range(36):
            mid = 0.5 * (lo + hi)
            th = torch.tanh(mid.view(B, 1, 1) * abs_J)
            val = (th * th).sum(dim=(1, 2)) / float(N)
            lo = torch.where(val < 1.0, mid, lo)
            hi = torch.where(val >= 1.0, mid, hi)
        beta_t = torch.where(is_zero, torch.ones_like(lo), 0.5 * (lo + hi))
    else:
        beta_t = torch.as_tensor(betas, dtype=torch.float64, device=dev)

    th = torch.tanh(beta_t.view(B, 1, 1) * Jt).masked_fill(eye_mask, 0.0).clamp(-0.96, 0.96)
    denom = 1.0 - th * th
    H = -(th / denom)
    diag = 1.0 + ((th * th) / denom).sum(dim=2)
    idx = torch.arange(N, device=dev)
    H[:, idx, idx] = diag

    evals_t, evecs_t = torch.linalg.eigh(H)
    torch.cuda.synchronize()
    evals_np = evals_t.cpu().numpy().astype(np.float64)
    evecs_np = evecs_t.cpu().numpy().astype(np.float64)
    betas_np = beta_t.cpu().numpy().astype(np.float64)

    k_locs = np.empty(B, dtype=np.int64)
    for b in range(B):
        k_locs[b] = _count_phase_modes_cpu(
            J_arr[b], evals_np[b], evecs_np[b], bulk_margin=bulk_margin, cross_cut_thr=cross_cut_thr
        )
    return k_locs, evals_np, betas_np
