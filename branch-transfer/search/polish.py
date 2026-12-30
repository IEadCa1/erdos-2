"""Optional block optimization with all cross-level prices held fixed.

Free diagonals are fitted and checked again by reprice.py. This routine
only proposes prices and a low-rank starting factor for the final pass.
"""

from reprice import dot, minimize, np, require
from word_prices import terms
from scipy.sparse import coo_matrix


def contributions(model, t):
    # Each symmetric off-diagonal entry contributes twice its product.
    for (i, j, last, sign), fee in model.siblings.pool.items():
        if last >= t and fee > 0:
            yield i, j, -0.5 * fee * (sign if last == t else 1)
    for row, fee in model.joint.pool.items():
        if fee > 0:
            for level, i, j, value in terms(row):
                if level == t:
                    yield i, j, -fee * value / (2 << t)


def frozen(model, t):
    price = model.C.copy() if t == 0 else model.edges[t].matrix()
    for e in model.edges[t + 1 :]:
        price += e.matrix()
    data = np.asarray(list(contributions(model, t)), dtype=float).reshape(-1, 3)
    if len(data):
        i, j, w = data.T
        H = coo_matrix((w, (i.astype(int), j.astype(int))), shape=(model.nf, model.nf)).tocsr()
        price += model.At @ (H + H.T) @ model.A
    return price


def optimize(model, args, sampler, t):
    n = model.n
    C = frozen(model, t)
    A, At = model.A, model.At
    tau = model.tau[t]
    u = model.u[t]
    x = model.x[t].copy()
    d = model.dual[t].copy()
    base = np.maximum(1.0e-11, 0.5 * np.asarray(abs(C).sum(axis=1)).ravel()) + 0.25 * tau * u**2
    # Preserve relative scales on inherited laws. Their two coefficients
    # differ in size, so one unscaled common gradient step is ineffective.
    weights = model.prices[t].copy()
    weights[:n] = base
    tri = model.triples[t]
    tri.pool = {key: v for key, v in tri.pool.items() if v > 1.0e-19}
    tail = min(args.polish, 8)
    prices = []
    for step in range(args.polish):
        if step == 0 or (step % 5 == 0 and step < args.polish - tail):
            if not getattr(args, "basic", False) and step < args.polish - tail:
                for key in sampler(A @ x, weights, d, model.rng):
                    tri.pool.setdefault(key, 0.0)
            tri.rebuild(weights)
        gain = min(3.0, 0.8 + step / 19) if step < args.polish - 15 else 1.25
        cd = weights * gain
        cm = tri.factor * gain * 2.8
        scale = 1 / np.sqrt(model.square @ (cd + tri.M.T @ cm) + base + tau * u**2)

        def objective(vec):
            nonlocal free
            y = vec.reshape(n, -1) * scale[:, None]
            z = A @ y
            g = C @ y + tau * u[:, None] * (u @ y)
            zz = dot(z, z)
            groups = tri.D @ z
            free = np.maximum(0, d + cd * (zz - 1))
            old = tri.cur
            new = np.maximum(0, old + cm * ((tri.M @ zz - dot(groups, groups)) * 0.5 - 1))
            tri.next = new
            loss = (g * y).sum() + 0.5 * (
                ((free - d) * (free + d) / cd).sum() + ((new - old) * (new + old) / cm).sum()
            )
            delta = (free + 0.5 * (tri.M.T @ new))[:, None] * z - 0.5 * (
                tri.D.T @ (new[:, None] * groups)
            )
            grad = (g + At @ delta) * scale[:, None]
            return 1.0e4 * loss, 2.0e4 * grad.ravel()

        free = None
        res = minimize(
            objective,
            (x / scale[:, None]).ravel(),
            method="L-BFGS-B",
            jac=True,
            options={"maxiter": args.inner, "gtol": 1.0e-7, "ftol": 1.0e-14, "maxcor": 6},
        )
        require(np.isfinite(res.fun), "nonfinite layer objective")
        objective(res.x)
        x = res.x.reshape(n, -1) * scale[:, None]
        d = free
        tri.update()
        if step >= args.polish - tail:
            prices.append((d, tri.cur.copy()))
        if step % 10 == 0 or step + 1 == args.polish:
            print(
                "Level",
                t + 1,
                "pass",
                step + 1,
                "unverified fee",
                float(d.sum() + tri.cur.sum()),
                flush=True,
            )
    model.x[t] = x
    model.dual[t] = np.mean([q for q, h in prices], axis=0)
    tri.cur = np.mean([h for q, h in prices], axis=0)
    tri.pool = dict(zip(tri.pool, tri.cur))
