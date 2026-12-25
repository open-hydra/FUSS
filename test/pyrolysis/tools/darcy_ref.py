#!/usr/bin/env python3
"""darcy_ref.py -- a 1-D replica of FUSS's type-2 pressure step, and its fully implicit reference.

Not FUSS: a finite-volume model of the discretisation of Mod_Darcy.f90 (Solve_Pressure / Assemble) on a uniform slab of
N cells along x, frozen temperature, per unit cross-section (V = dx):

  interior face (i, i+1):  C = (Gamma_i + Gamma_{i+1}) / (2 dx)                       (Face_Terms, Darcy_Face)
  the open face of cell c: Cw = (Gamma_c + Gamma(q, chi_c)) / dx, half-cell closure  (Wall_Terms, Darcy_Boundary_Face)
  the other end:           sealed (no flux)
  inflow into cell i:      F_i(p; Gamma) = sum_j C_ij (p_j - p_i) + Cw (q - p_c)
  Gamma = p W K(chi) / (R T mu), K = K_c + (K_v - K_c)(1 - chi), eta = eps(chi) W / (R T)  (Darcy_Cell_Coeffs)
  eps(chi) = eps_c + (eps_v - eps_c)(1 - chi)                                          (Solid_State, one reaction)
  one reaction: d chi/dt = kappa (1 - chi)^m, kappa = A exp(-E/(R T)), the exact frozen-kappa propagator
  (Advance_Reaction); production pi = epsrhoF d chi/dt + pi_src; the wall value q = p_w(t) may move in time.

Two integrations:
  reference(sl, t_out, dt_ref)  the semi-discrete system d(eta(chi(t)) p)/dt = F(p; Gamma(p, chi(t)))/V + pi(t),
                                chi(t) exact,
                                integrated by a FULLY implicit TR-BDF2 (Newton at every stage, the coefficients at the
                                stage's own time and pressure, no prediction, no lag) with steps <= dt_ref, each output
                                time hit exactly. It shares FUSS's space discretisation, not its time scheme.
  be_seq(sl, dts)               FUSS's backward Euler on a given step sequence: Gamma at (p^n, chi^n), the wall Gamma at
                                (q(t^{n+1}), chi^n), eta* = Eta_Star(eta^n, eta^{n-1}), pi* over the step, and the
                                doubled first step of a new run (Mod_Explicit, Darcy_First_Step_History: eta^{n-1} =
                                2 eta^0 - eta(chi of the first pass)): the validity check of the replica.

Cells are numbered as FUSS's i (x increasing); the open face is face 1 (x = 0, `open_face = 1`) or face 2 (x = L).
Python 3.6, no numpy (as the other pyrolysis tools). The constants of R and of the TR-BDF2 stages are FUSS's.
"""
import bisect
import json
import math
import os

R = 8.314471469                    # FUSS_Parameters_m (as darcy_tools.R_UNIV)
GAM = 2.0 - math.sqrt(2.0)         # TR-BDF2 stage time
DD = GAM / 2.0                     # its diagonal coefficient
WW = math.sqrt(2.0) / 4.0          # its explicit weights


def adv(chi0, kap, m, dt):
    """Advance_Reaction (Lib_Pyrolysis.f90), one cell"""
    if kap <= 0.0:
        return chi0
    y0 = 1.0 - chi0
    if m == 1.0:
        y = y0 * math.exp(-kap * dt)
    else:
        br = y0 ** (1.0 - m) - (1.0 - m) * kap * dt
        y = 0.0 if br <= 0.0 else br ** (1.0 / (1.0 - m))
    return max(min(1.0 - y, 1.0), chi0)


def thomas(lo, dg, up, rhs):
    """tridiagonal solve: lo[i] multiplies x[i-1] (lo[0] unused), up[i] multiplies x[i+1] (up[-1] unused)"""
    n = len(dg)
    c = [0.0] * n
    d = [0.0] * n
    c[0] = up[0] / dg[0] if n > 1 else 0.0
    d[0] = rhs[0] / dg[0]
    for i in range(1, n):
        den = dg[i] - lo[i] * c[i - 1]
        c[i] = up[i] / den if i < n - 1 else 0.0
        d[i] = (rhs[i] - lo[i] * d[i - 1]) / den
    x = [0.0] * n
    x[-1] = d[-1]
    for i in range(n - 2, -1, -1):
        x[i] = d[i] - c[i] * x[i + 1]
    return x


class Slab:
    def __init__(self, N, L, eps, W, mu, T, Kv, Kc, p0, pw, open_face=2, A=0.0, E=0.0, m=1.0, epsrhoF=0.0,
                 pi_src=0.0, eps_c=None):
        self.N, self.L, self.eps, self.W, self.mu, self.T = N, L, eps, W, mu, T
        self.eps_c = eps if eps_c is None else eps_c       # eps is the virgin porosity eps_g_v
        self.Kv, self.Kc, self.p0 = Kv, Kc, p0
        self.pw = pw if callable(pw) else (lambda t, v=pw: v)
        self.open_face = open_face
        self.A, self.E, self.m, self.epsrhoF, self.pi_src = A, E, m, epsrhoF, pi_src
        self.dx = L / N
        self.oc = 0 if open_face == 1 else N - 1            # the cell of the open face

    def kappa(self):
        return self.A * math.exp(-self.E / (R * self.T)) if self.A > 0.0 else 0.0

    def a(self, chi):
        """Gamma / p of a cell"""
        return self.W * (self.Kc + (self.Kv - self.Kc) * (1.0 - chi)) / (R * self.T * self.mu)

    def eta(self, chi=0.0):
        """eta of a cell at progress chi (eps_c + 0 (1 - chi) = eps exactly when eps_c = eps: the constant of before)"""
        e = self.eps_c + (self.eps - self.eps_c) * (1.0 - chi)
        return e * self.W / (R * self.T)

    def rate(self, chi):
        return self.epsrhoF * self.kappa() * (1.0 - chi) ** self.m + self.pi_src

    def chi_at(self, t):
        return adv(0.0, self.kappa(), self.m, t)


def table_pw(path):
    """p_w(t) of a 306 env table or a 307 coupled-env-file (t in column 1, p_w in column 2): linear in t between
    the rows, clamped outside them, in the form of Series_Data_m's time_table_eval (the function the solver is given)"""
    rows = []
    for line in open(path):
        if line.startswith("//") or not line.strip():
            continue
        v = [float(x) for x in line.split()]
        rows.append((v[0], v[1]))
    ts = [r[0] for r in rows]

    def pw(t):
        if t <= ts[0]:
            return rows[0][1]
        if t >= ts[-1]:
            return rows[-1][1]
        k = bisect.bisect_left(ts, t)          # ts[k-1] < t <= ts[k], as Series_Data_m's time_table_eval
        if ts[k] == t:
            return rows[k][1]
        (t0, p0), (t1, p1) = rows[k - 1], rows[k]
        return p0 + (t - t0) / (t1 - t0) * (p1 - p0)
    return pw


def from_case(case, table=False):
    """the slab of a make_exact_case.py case (pressure_transient or kinetic_slab), from its case.json; a moving wall
    pressure (--pw-wave) is the exact p_w(t), or with table=True the case's face table as the solver reads it"""
    meta = json.load(open(os.path.join(case, "case.json")))
    kind = meta["kind"]
    if kind == "pressure_transient":
        return meta, Slab(meta["ncells"], meta["L"], meta["eps"], meta["W"], meta["mu"], meta["T0"], meta["K"], meta["K"],
                          meta["p0"], meta["pw"], open_face=2)
    if kind == "kinetic_slab":
        if meta.get("nblocks", 1) != 1:
            raise ValueError("darcy_ref models one slab: %s has %d blocks" % (case, meta["nblocks"]))
        pw = meta["pw"][0] if isinstance(meta["pw"], list) else meta["pw"]
        if meta.get("pw_wave") and table:
            pw = table_pw(os.path.join(case, meta["pw_file"]))
        elif meta.get("pw_wave"):          # the exact p_w(t) the face table samples (make_exact_case --pw-wave)
            amp, per = (float(v) for v in meta["pw_wave"].split(",")[:2])
            pw = (lambda t, q=pw, a=amp, P=per: q * (1.0 + a * math.sin(2.0 * math.pi * t / P)))
        return meta, Slab(meta["ncells"], meta["L"], meta["eps"], meta["W"], meta["mu"], meta["T0"], meta["Kv"],
                          meta["Kc"], meta["p0"], pw, open_face=1, A=meta["A"], E=0.0, m=1.0,
                          epsrhoF=meta["epsrhoF"], pi_src=meta["pi_src"], eps_c=meta.get("eps_c"))
    raise ValueError("darcy_ref has no model of a %s case" % kind)


def inflow(sl, p, ac, q, aw):
    """F_i (per unit area) with the interior conductances of Gamma = ac p and the open face's Gamma_w = aw q"""
    N, dx = sl.N, sl.dx
    F = [0.0] * N
    for i in range(N - 1):
        fl = 0.5 * (ac[i] * p[i] + ac[i + 1] * p[i + 1]) / dx * (p[i + 1] - p[i])
        F[i] += fl
        F[i + 1] -= fl
    c = sl.oc
    F[c] += (ac[c] * p[c] + aw * q) / dx * (q - p[c])
    return F


def reference(sl, t_out, dt_ref, newton_tol=1.0e-14):
    """p at every time of t_out (ascending, > 0) by the fully implicit TR-BDF2 described above"""
    N, dx, V = sl.N, sl.dx, sl.dx
    p = [sl.p0] * N
    t = 0.0
    outs = []

    def F_J(pv, ac, q, aw):
        F = inflow(sl, pv, ac, q, aw)
        Jd = [0.0] * N
        Jl = [0.0] * N            # dF_i / dp_{i-1}
        Ju = [0.0] * N            # dF_i / dp_{i+1}
        for i in range(N - 1):
            dpf = pv[i + 1] - pv[i]
            C = 0.5 * (ac[i] * pv[i] + ac[i + 1] * pv[i + 1]) / dx
            di = 0.5 * ac[i] * dpf / dx - C
            dj = 0.5 * ac[i + 1] * dpf / dx + C
            Jd[i] += di
            Ju[i] += dj
            Jd[i + 1] -= dj
            Jl[i + 1] -= di
        c = sl.oc
        cw = (ac[c] * pv[c] + aw * q) / dx
        Jd[c] += ac[c] / dx * (q - pv[c]) - cw
        return F, Jd, Jl, Ju

    def stage(const, coef, tc, guess):
        """solve e p V - coef F(p; tc) = const by Newton"""
        chi = sl.chi_at(tc)
        e = sl.eta(chi)
        ac = [sl.a(chi)] * N
        q = sl.pw(tc)
        aw = sl.a(chi)
        pv = list(guess)
        for _ in range(60):
            F, Jd, Jl, Ju = F_J(pv, ac, q, aw)
            r = [e * pv[i] * V - coef * F[i] - const[i] for i in range(N)]
            dp = thomas([-coef * x for x in Jl], [e * V - coef * x for x in Jd], [-coef * x for x in Ju],
                        [-x for x in r])
            pv = [pv[i] + dp[i] for i in range(N)]
            if max(abs(x) for x in dp) <= newton_tol * max(abs(x) for x in pv):
                break
        return pv, inflow(sl, pv, ac, q, aw)

    for tk in t_out:
        while t < tk * (1.0 - 1.0e-13):
            h = min(dt_ref, tk - t)
            chin = sl.chi_at(t)
            an = sl.a(chin)
            Fn = inflow(sl, p, [an] * N, sl.pw(t), an)
            pin = sl.rate(chin)
            pig = sl.rate(sl.chi_at(t + GAM * h))
            pi1 = sl.rate(sl.chi_at(t + h))
            en = sl.eta(chin)
            Gn = [en * x * V for x in p]
            pg, Fg = stage([Gn[i] + DD * h * (Fn[i] + pin * V) + DD * h * pig * V for i in range(N)], DD * h,
                           t + GAM * h, p)
            p, _ = stage([Gn[i] + h * WW * (Fn[i] + pin * V + Fg[i] + pig * V) + DD * h * pi1 * V for i in range(N)],
                         DD * h, t + h, pg)
            t = tk if abs(t + h - tk) <= 1.0e-13 * max(1.0, tk) else t + h
        outs.append(list(p))
    return outs


def eta_star(e, ep):
    es = 2.0 * e - ep
    return e if es < 0.5 * e else es


def be_step(sl, st, h):
    """one backward-Euler step of FUSS (frozen T), state st = dict(p, chi, eta_st, eta_prev, t)"""
    N, dx, V = sl.N, sl.dx, sl.dx
    kap = sl.kappa()
    q = sl.pw(st["t"] + h)
    ac = [sl.a(c) for c in st["chi"]]
    aw = sl.a(st["chi"][sl.oc])
    en = [sl.eta(c) for c in st["chi"]]
    es = [eta_star(en[i], st["eta_prev"][i]) for i in range(N)]
    chi1 = [adv(c, kap, sl.m, h) for c in st["chi"]]
    P1 = [sl.epsrhoF * (chi1[i] - st["chi"][i]) + sl.pi_src * h for i in range(N)]
    lo, dg, up = [0.0] * N, [es[i] * V / h for i in range(N)], [0.0] * N
    rhs = [st["eta_st"][i] * st["p"][i] * V / h + P1[i] * V / h for i in range(N)]
    for i in range(N - 1):
        C = 0.5 * (ac[i] * st["p"][i] + ac[i + 1] * st["p"][i + 1]) / dx
        dg[i] += C
        dg[i + 1] += C
        up[i] -= C
        lo[i + 1] -= C
    c = sl.oc
    cw = (ac[c] * st["p"][c] + aw * q) / dx
    dg[c] += cw
    rhs[c] += cw * q
    p1 = thomas(lo, dg, up, rhs)
    # Darcy_Mass_Correction: realised - predicted = 0 here (the exact propagator at frozen T in both)
    return {"p": p1, "chi": chi1, "eta_st": es, "eta_prev": en, "t": st["t"] + h}


def be_seq(sl, dts):
    """FUSS's backward Euler on the step sequence dts (a new run: the doubled first step); {round(t, 9): p}"""
    N = sl.N
    e = sl.eta(0.0)
    st = {"p": [sl.p0] * N, "chi": [0.0] * N, "eta_st": [e] * N, "eta_prev": [e] * N, "t": 0.0}
    s1 = be_step(sl, st, dts[0])
    st["eta_prev"] = [2.0 * e - sl.eta(c) for c in s1["chi"]]    # 2 eta(chi^0) - eta(chi of the first pass)
    del s1
    out = {}
    for h in dts:
        st = be_step(sl, st, h)
        out[round(st["t"], 9)] = list(st["p"])
    return out


def darcy_steps(case):
    """the step sequence of a run from OUTPUT/darcy.txt (one row per step and block: the first block's rows)"""
    ts, seen = [], set()
    for line in open(os.path.join(case, "OUTPUT", "darcy.txt")):
        s = line.split()
        if not s or s[0].startswith("#"):
            continue
        it = int(s[0])
        if it in seen:
            continue
        seen.add(it)
        ts.append(float(s[1]))
    return [ts[0]] + [b - a for a, b in zip(ts[:-1], ts[1:])]


def selftest():
    """the linear limit against the closed-form semi-discrete solution (small dp, K constant, no kinetics)"""
    N, L, D = 8, 0.05, 1.0e-3
    eps, W, mu, T, p0, dp = 0.8, 0.022, 3e-5, 298.15, 101325.0, 1.0e-3
    K = D * eps * mu / p0
    sl = Slab(N, L, eps, W, mu, T, K, K, p0, p0 + dp, open_face=2)
    t = 0.3 * L * L / D
    p = reference(sl, [t], t / 400.0)[-1]
    dx = L / N
    ex = []
    for i in range(N):
        s = 0.0
        for k in range(1, N + 1):
            th = (2 * k - 1) * math.pi / (2 * N)
            lam = 4.0 * D / dx ** 2 * math.sin(0.5 * th) ** 2
            v = [math.cos(th * (j + 0.5)) for j in range(N)]
            s += (-dp) * sum(v) / sum(x * x for x in v) * v[i] * math.exp(-lam * t)
        ex.append(p0 + dp + s)
    err = max(abs(a - b) for a, b in zip(p, ex)) / dp
    print("darcy_ref selftest: linear limit, max |p - p_semi-discrete| / dp = %.3e (O(dp/p0) = %.1e)" % (err, dp / p0))
    return err < 1.0e-6


if __name__ == "__main__":
    import sys
    sys.exit(0 if selftest() else 1)
