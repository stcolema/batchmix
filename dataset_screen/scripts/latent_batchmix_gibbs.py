"""Prototype Gibbs sampler: batch-aware clustering in a latent factor space.

Model, for item i in batch b = b(i), with features centred:

    x_i = Lambda eta_i + e_i,              e_ip ~ N(0, sigma2[b, p])
    eta_i | c_i = k ~ N(mu_k + delta_b, Delta_k),   eta_i in R^d
    c_i | b ~ Categorical(pi_b),           pi_b ~ Dirichlet(1)
    Lambda_pj ~ N(0, omega2_j),            omega2_j ~ IG(a_w, b_w)
    sigma2[b, p] ~ IG(a_s, b_s * v_p)      v_p = sample variance of feature p
    mu_k ~ N(0, tau_mu^2 I),  delta_b ~ N(0, tau_delta^2 I),  Delta_k ~ IW(nu0, Psi0)

The batch location effect lives in the latent space (delta_b, a shift of the
class means as in batchmix); the batch scale effect lives on the residual
variance (sigma2 varies by batch and feature). Every full conditional is
conjugate, so one sweep costs O(N P d^2) for the loadings and O(N d^3) for the
latent scores.

Lambda, eta, mu and delta are identified only up to an invertible map of the
latent space, so the script reports only invariant quantities: the partition,
batch shifts in the observed space (Lambda delta_b, as contrasts between
batches), and corrected data.

Usage:
    python latent_batchmix_gibbs.py <data_dir> <out_dir> <stamp>
data_dir holds mtbls79_raw_X.csv, mtbls79_raw_meta.csv, mtbls79_authors_X.csv,
batchmix_pc_scores_and_fixed.csv (the PC scores and labelled set of the earlier
PCA + batchmix fit) and batchmix_pc_shift_contrasts.csv.
"""
import sys
import time
import numpy as np
import pandas as pd

LOG2PI = np.log(2 * np.pi)


def rinvgamma(rng, shape, rate):
    return rate / rng.gamma(shape, 1.0, size=np.shape(rate))


def rinvwishart(rng, nu, scale):
    """Draw from IW(nu, scale) via the Bartlett decomposition of the Wishart."""
    d = scale.shape[0]
    L = np.linalg.cholesky(np.linalg.inv(scale))
    A = np.tril(rng.standard_normal((d, d)), -1)
    A[np.diag_indices(d)] = np.sqrt(rng.chisquare(nu - np.arange(d)))
    LA = L @ A
    return np.linalg.inv(LA @ LA.T)


def mvn_from_precision(rng, prec, rhs):
    """Draw N(prec^{-1} rhs, prec^{-1}); prec (..., d, d), rhs (..., d)."""
    L = np.linalg.cholesky(prec)
    mean = np.linalg.solve(prec, rhs[..., None])[..., 0]
    z = rng.standard_normal(rhs.shape)
    return mean + np.linalg.solve(np.swapaxes(L, -1, -2), z[..., None])[..., 0]


def run_chain(X, batch, fixed, labels, K, d, n_iter, thin, seed, store_from):
    rng = np.random.default_rng(seed)
    N, P = X.shape
    B = batch.max() + 1
    nb = np.bincount(batch, minlength=B)
    v = X.var(0)

    # Hyperparameters (weakly informative; the latent scale is set by these).
    a_s, b_s = 2.0, 0.25            # prior mean of sigma2[b, p] = 0.25 v_p
    a_w, b_w = 2.0, 0.1
    tau_mu2, tau_delta2 = 2.0**2, 1.0
    nu0 = d + 4
    Psi0 = (nu0 - d - 1) * 0.1 * np.eye(d)   # prior mean of Delta_k = 0.1 I

    # Start from the PCA solution with eta scaled to unit variance, plus jitter.
    U, S, Vt = np.linalg.svd(X, full_matrices=False)
    eta = np.sqrt(N) * U[:, :d] + 0.05 * rng.standard_normal((N, d))
    Lam = Vt[:d].T * S[:d] / np.sqrt(N)
    sigma2 = np.tile(0.5 * v, (B, 1))
    omega2 = np.full(d, 0.1)
    c = labels.copy()
    free = fixed == 0
    c[free] = rng.integers(0, K, free.sum())
    mu = np.zeros((K, d)); delta = np.zeros((B, d))
    Delta = np.tile(np.eye(d) * 0.1, (K, 1, 1))
    pi = np.full((B, K), 1.0 / K)

    draws = {"loglik_obs": [], "loglik_lat": [], "c": [], "shift_obs": [], "Xcorr_sum": 0.0,
             "n_kept": 0, "sigma2_batch": []}
    for it in range(n_iter):
        # Allocations (unlabelled items only), conditional on eta.
        Dinv = np.linalg.inv(Delta)
        logdet = np.linalg.slogdet(Delta)[1]
        logp = np.empty((N, K))
        for k in range(K):
            r = eta - mu[k] - delta[batch]
            logp[:, k] = np.log(pi[batch, k]) - 0.5 * (logdet[k] + np.einsum("ij,jk,ik->i", r, Dinv[k], r))
        logp -= logp.max(1, keepdims=True)
        p = np.exp(logp); p /= p.sum(1, keepdims=True)
        u = rng.random(N)
        new_c = (p.cumsum(1) < u[:, None]).sum(1)
        c[free] = new_c[free]

        # Batch-specific mixture weights.
        for b in range(B):
            pi[b] = rng.dirichlet(1.0 + np.bincount(c[batch == b], minlength=K))

        # Class means mu_k | eta, delta, Delta_k.
        for k in range(K):
            idx = c == k
            prec = idx.sum() * Dinv[k] + np.eye(d) / tau_mu2
            rhs = Dinv[k] @ (eta[idx] - delta[batch[idx]]).sum(0)
            mu[k] = mvn_from_precision(rng, prec, rhs)
        # Batch shifts delta_b | eta, mu, Delta.
        for b in range(B):
            idx = batch == b
            prec = np.eye(d) / tau_delta2 + Dinv[c[idx]].sum(0)
            rhs = np.einsum("ijk,ik->j", Dinv[c[idx]], eta[idx] - mu[c[idx]])
            delta[b] = mvn_from_precision(rng, prec, rhs)
        # Class covariances.
        for k in range(K):
            idx = c == k
            r = eta[idx] - mu[k] - delta[batch[idx]]
            Delta[k] = rinvwishart(rng, nu0 + idx.sum(), Psi0 + r.T @ r)
        Dinv = np.linalg.inv(Delta)

        # Latent scores, grouped by (batch, class) so each group shares a precision.
        for b in range(B):
            LtSL = Lam.T @ (Lam / sigma2[b][:, None])
            for k in range(K):
                idx = np.where((batch == b) & (c == k))[0]
                if idx.size == 0:
                    continue
                prec = LtSL + Dinv[k]
                rhs = (X[idx] / sigma2[b]) @ Lam + Dinv[k] @ (mu[k] + delta[b])
                eta[idx] = mvn_from_precision(rng, np.broadcast_to(prec, (idx.size, d, d)).copy(), rhs)

        # Loadings, one d-dimensional Gaussian per feature, batched over features.
        prec = np.broadcast_to(np.diag(1.0 / omega2), (P, d, d)).copy()
        rhs = np.zeros((P, d))
        for b in range(B):
            eb = eta[batch == b]
            prec += (eb.T @ eb)[None] / sigma2[b][:, None, None]
            rhs += (X[batch == b].T @ eb) / sigma2[b][:, None]
        Lam = mvn_from_precision(rng, prec, rhs)
        omega2 = rinvgamma(rng, a_w + P / 2, b_w + 0.5 * (Lam**2).sum(0))

        # Residual variances by batch and feature.
        R = X - eta @ Lam.T
        for b in range(B):
            sigma2[b] = rinvgamma(rng, a_s + nb[b] / 2, b_s * v + 0.5 * (R[batch == b] ** 2).sum(0))

        if it % thin == 0:
            ll_obs = -0.5 * (np.log(sigma2[batch]).sum() + (R**2 / sigma2[batch]).sum() + N * P * LOG2PI)
            r = eta - mu[c] - delta[batch]
            ll_lat = -0.5 * (np.linalg.slogdet(Delta)[1][c].sum() + np.einsum("ij,ijk,ik->", r, Dinv[c], r) + N * d * LOG2PI)
            draws["loglik_obs"].append(ll_obs); draws["loglik_lat"].append(ll_lat)
            if it >= store_from:
                draws["c"].append(c.copy())
                shift = delta @ Lam.T                       # B x P, observed-space batch shifts
                shift_c = shift - shift.mean(0)
                draws["shift_obs"].append(shift_c)
                # Corrected data: remove the batch shift contrast, and rescale
                # each residual from its batch's variance to the geometric mean
                # over batches.
                s_ref = np.exp(np.log(sigma2).mean(0))
                Xc = X - shift_c[batch] - R + R * np.sqrt(s_ref / sigma2[batch])
                draws["Xcorr_sum"] = draws["Xcorr_sum"] + Xc
                draws["n_kept"] += 1
                draws["sigma2_batch"].append(np.median(sigma2 / s_ref, axis=1))
    draws["Xcorr"] = draws.pop("Xcorr_sum") / draws.pop("n_kept")
    for key in ("loglik_obs", "loglik_lat", "c", "shift_obs", "sigma2_batch"):
        draws[key] = np.asarray(draws[key])
    return draws


def split_rhat(chains):
    """Rank-normalised split-R-hat (Vehtari et al. 2021, bulk version)."""
    from scipy.stats import norm, rankdata
    x = np.asarray(chains)
    n = x.shape[1] // 2
    x = np.concatenate([x[:, :n], x[:, n:2 * n]], 0)
    z = norm.ppf((rankdata(x).reshape(x.shape) - 3 / 8) / (x.size + 1 / 4))
    m, n = z.shape
    W = z.var(1, ddof=1).mean()
    Bv = n * z.mean(1).var(ddof=1)
    return np.sqrt(((n - 1) / n * W + Bv / n) / W)


def ari(a, b):
    tab = pd.crosstab(a, b).values
    ch2 = lambda x: (x * (x - 1) / 2).sum()
    idx, ea, eb, n2 = ch2(tab), ch2(tab.sum(1)), ch2(tab.sum(0)), ch2(np.array([tab.sum()]))
    exp = ea * eb / n2
    return (idx - exp) / ((ea + eb) / 2 - exp)


if __name__ == "__main__":
    data_dir, out_dir, stamp = sys.argv[1:4]
    n_chains, n_iter, thin = 4, int(sys.argv[4]) if len(sys.argv) > 4 else 6000, 5
    dims = [int(x) for x in sys.argv[5].split(",")] if len(sys.argv) > 5 else [5, 10]
    X_raw = pd.read_csv(f"{data_dir}/mtbls79_raw_X.csv", index_col=0)
    meta = pd.read_csv(f"{data_dir}/mtbls79_raw_meta.csv", index_col=0)
    ref = pd.read_csv(f"{data_dir}/batchmix_pc_scores_and_fixed.csv", index_col=0)
    X_auth = pd.read_csv(f"{data_dir}/mtbls79_authors_X.csv", index_col=0)
    assert (ref.index == X_raw.index).all()

    centre = X_raw.values.mean(0)
    X = X_raw.values - centre
    batch = meta["batch"].values.astype(int) - 1
    truth = meta["Class"].map({"C": 0, "S": 1, "QC": 2}).values
    fixed_semi = ref["fixed_semi"].values.astype(int)
    K = 3

    # Same PCA basis as the PCA + batchmix analysis; align signs with R's prcomp.
    _, _, Vt = np.linalg.svd(X, full_matrices=False)
    V5 = Vt[:5].T
    sign = np.sign(((X @ V5) * ref[[f"PC{j}" for j in range(1, 6)]].values).sum(0))
    V5 = V5 * sign
    proj = lambda M: (M - centre) @ V5 if M.shape[1] == X.shape[1] else M

    results, rows = {}, []
    for d in dims:
        for mode in ("semi", "unsup"):
            fixed = fixed_semi if mode == "semi" else np.zeros_like(fixed_semi)
            labels = np.where(fixed == 1, truth, 0)
            t0 = time.time()
            chains = [run_chain(X, batch, fixed, labels, K, d, n_iter, thin, seed=100 * d + j + (0 if mode == "semi" else 50),
                                store_from=n_iter // 2) for j in range(n_chains)]
            secs = time.time() - t0
            half = len(chains[0]["loglik_obs"]) // 2
            rh_obs = split_rhat([ch["loglik_obs"][half:] for ch in chains])
            rh_lat = split_rhat([ch["loglik_lat"][half:] for ch in chains])
            # Allocation: posterior class frequencies pooled over chains (semi:
            # labels anchored by the labelled items); unsupervised: ARI per draw.
            if mode == "semi":
                freq = np.mean([np.mean(ch["c"] == truth, 0) for ch in chains], 0)
                acc = freq[fixed == 0].mean(); minp = freq[fixed == 0].min()
                lab = f"accuracy (posterior prob. of true class, mean over unlabelled) {acc:.3f}, min {minp:.3f}"
            else:
                ari_chain = [np.mean([ari(c, truth) for c in ch["c"][::10]]) for ch in chains]
                lab = "mean ARI per chain " + ", ".join(f"{a:.2f}" for a in ari_chain)
            # Shift contrasts projected onto PC1-5, pooled over chains whose
            # observed-data log-likelihood is within 50 of the best (drops stuck chains).
            best = max(np.mean(ch["loglik_obs"][half:]) for ch in chains)
            good = [ch for ch in chains if np.mean(ch["loglik_obs"][half:]) > best - 50]
            S = np.concatenate([ch["shift_obs"] for ch in good]) @ V5        # draws x B x 5
            Xcorr = np.mean([ch["Xcorr"] for ch in good], 0) + centre
            sig = np.concatenate([ch["sigma2_batch"] for ch in good])
            print(f"\n== d = {d}, {mode}: {secs:.0f} s for {n_chains} chains x {n_iter} sweeps")
            print(f"   split-Rhat: observed-data loglik {rh_obs:.3f}, latent loglik {rh_lat:.3f}; chains kept {len(good)}/{n_chains}")
            print("   mean observed loglik per chain:", ", ".join(f"{np.mean(ch['loglik_obs'][half:]):.0f}" for ch in chains))
            print("  ", lab)
            print("   median residual-variance ratio by batch (batch / geometric mean):", np.round(sig.mean(0), 2))
            results[(d, mode)] = dict(S=S, Xcorr=Xcorr)
            for b in range(8):
                for j in range(5):
                    rows.append(dict(d=d, mode=mode, PC=f"PC{j+1}", batch=b + 1, mean=S[:, b, j].mean(),
                                     lo=np.quantile(S[:, b, j], 0.05), hi=np.quantile(S[:, b, j], 0.95)))
    shifts = pd.DataFrame(rows)
    shifts.to_csv(f"{out_dir}/{stamp}_latent_shift_contrasts.csv", index=False)

    # Metrics in the PC1-5 basis, as for the PCA + batchmix analysis.
    cls = meta["Class"].values; ind = meta["Class2"].values; bio = cls != "QC"
    def metrics(Y, keep, label):
        out = []
        for j in range(5):
            y = pd.Series(Y[keep, j]); g = pd.Series(cls[keep]); b = pd.Series(batch[keep]); i = pd.Series(ind[keep])
            r = y - y.groupby(g).transform("mean")
            eta2 = r.groupby(b).transform("mean").var() / r.var()
            ni = i.value_counts(); k = len(ni); Nn = ni.sum()
            msb = (ni * (r.groupby(i).mean() - r.mean()) ** 2).sum() / (k - 1)
            msw = ((r - r.groupby(i).transform("mean")) ** 2).sum() / (Nn - k)
            n0 = (Nn - (ni**2).sum() / Nn) / (k - 1)
            out.append(dict(data=label, PC=f"PC{j+1}", eta2_batch=eta2, icc=(msb - msw) / (msb + (n0 - 1) * msw), sd_within=r.std()))
        return out
    Yraw = X @ V5
    Yauth = pd.DataFrame((X_auth.values - centre) @ V5, index=X_auth.index).reindex(X_raw.index).values
    keep_auth = bio & ~np.isnan(Yauth[:, 0])
    met = metrics(Yraw, bio, "Uncorrected") + metrics(Yauth, keep_auth, "Authors' correction")
    bm = pd.read_csv(f"{data_dir}/batchmix_pc_corrected_semi.csv", index_col=0).values
    met += metrics(bm, bio, "PCA + batchmix, semi-supervised")
    for (d, mode), r in results.items():
        met += metrics(proj(r["Xcorr"]), bio, f"Latent model d={d}, {mode}")
    met = pd.DataFrame(met)
    met["sd_ratio"] = met.sd_within / np.tile(met.sd_within[met.data == "Uncorrected"].values, len(met) // 5)
    met.to_csv(f"{out_dir}/{stamp}_latent_metrics.csv", index=False)
    print("\nMetrics on the biological spectra, PC2 and PC3:")
    print(met[met.PC.isin(["PC2", "PC3"])].pivot(index="data", columns="PC", values=["eta2_batch", "icc", "sd_ratio"]).round(2).to_string())
    np.savez(f"{out_dir}/{stamp}_latent_corrected_pcs.npz", **{f"d{d}_{m}": proj(r["Xcorr"]) for (d, m), r in results.items()},
             raw=Yraw, authors=Yauth, batchmix=bm, batch=batch, cls=cls)
