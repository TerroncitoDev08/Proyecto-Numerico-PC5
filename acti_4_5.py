import json, os, time
import numpy as np, scipy.io as sio, scipy.signal as ss
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

FS, LINEA, K = 12000.0, 60.0, 12
FALLAS = {"FTF": 0.39828, "BSF (2x)": 4.7135, "BPFO": 3.5848, "BPFI": 5.4152}
os.makedirs("figuras", exist_ok=True)
plt.rcParams.update({"font.family": "serif", "font.size": 8, "axes.grid": True, "grid.alpha": .3, "figure.dpi": 150})
C1, C2, C3 = "#1b5e7a", "#c4572a", "#6a8d3a"

def qr_householder(A):
    A, V = A.astype(float).copy(), []
    for j in range(A.shape[1]):
        x = A[j:, j]
        v = x.copy(); v[0] += np.copysign(np.linalg.norm(x), x[0]) if x[0] else np.linalg.norm(x)
        v /= np.linalg.norm(v)
        A[j:, j:] -= 2.0 * np.outer(v, v @ A[j:, j:])
        V.append(v)
    return V, np.triu(A[:A.shape[1], :A.shape[1]])

def aplicar_Qt(V, b):
    b = b.astype(float).copy()
    for j, v in enumerate(V): b[j:] -= 2.0 * v * (v @ b[j:])
    return b

def sust(M, y, atras=True):
    p, c = len(y), np.zeros(len(y))
    rng = range(p - 1, -1, -1) if atras else range(p)
    for i in rng:
        sl = slice(i + 1, None) if atras else slice(None, i)
        c[i] = (y[i] - M[i, sl] @ c[sl]) / M[i, i]
    return c

def mc_qr(A, x):
    V, R = qr_householder(A)
    y = aplicar_Qt(V, x)[:A.shape[1]]
    return sust(R, y, True), float(y @ y)

def cholesky(G):
    L = np.zeros_like(G)
    for j in range(G.shape[0]):
        s = G[j, j] - L[j, :j] @ L[j, :j]
        if s <= 0: raise np.linalg.LinAlgError("G no es definida positiva numéricamente")
        L[j, j] = np.sqrt(s)
        for i in range(j + 1, G.shape[0]): L[i, j] = (G[i, j] - L[i, :j] @ L[j, :j]) / L[j, j]
    return L

def mc_normales(A, x):
    L = cholesky(A.T @ A)
    return sust(L.T, sust(L, A.T @ x, False), True)

def matriz(t, f, extras=()):
    fks = [k * f for k in range(1, K + 1)] + [LINEA] + list(extras)
    return np.column_stack([np.ones_like(t)] + [fn(2 * np.pi * fk * t) for fk in fks for fn in (np.cos, np.sin)])

g = lambda t, x, f, h: (mc_qr(matriz(t, f + h), x)[1] - mc_qr(matriz(t, f - h), x)[1]) / (2 * h)

def secante(t, x, f0, f1, h, tol=1e-10, itmax=30):
    hist, g0, g1, nev = [f0, f1], g(t, x, f0, h), g(t, x, f1, h), 4
    for _ in range(itmax):
        f2 = f1 - g1 * (f1 - f0) / (g1 - g0)
        hist.append(f2)
        if abs(f2 - f1) < tol: break
        f0, g0, f1, g1, nev = f1, g1, f2, g(t, x, f2, h), nev + 2
    return f2, hist, nev

def biseccion(t, x, a, b, h, tol=1e-10, itmax=80):
    ga, nev, hist = g(t, x, a, h), 4, []
    assert ga * g(t, x, b, h) < 0, "g no cambia de signo en el intervalo"
    for _ in range(itmax):
        m = 0.5 * (a + b); gm = g(t, x, m, h); nev += 2; hist.append(m)
        if ga * gm <= 0: b = m
        else: a, ga = m, gm
        if b - a < tol: break
    return 0.5 * (a + b), hist, nev

def hibrido(t, x, a, b, h, tol=1e-10, itmax=60):
    ga, gb, nev, hist = g(t, x, a, h), g(t, x, b, h), 4, []
    fp, gp, fc, gc = a, ga, b, gb
    for _ in range(itmax):
        fn = fc - gc * (fc - fp) / (gc - gp)
        if not (min(a, b) < fn < max(a, b)): fn = 0.5 * (a + b)
        gn = g(t, x, fn, h); nev += 2; hist.append(fn)
        if ga * gn <= 0: b, gb = fn, gn
        else: a, ga = fn, gn
        fp, gp, fc, gc = fc, gc, fn, gn
        if len(hist) > 1 and abs(hist[-1] - hist[-2]) < tol: break
    return fn, hist, nev

def fft_pico(x, fs, lo, hi, pad=1):
    n = len(x) * pad
    X = np.abs(np.fft.rfft(x * np.hanning(len(x)), n))
    f = np.fft.rfftfreq(n, 1 / fs)
    m = (f > lo) & (f < hi)
    return f[m][np.argmax(X[m])]

def estimar_fr(y, T, fsd):
    n = int(round(T * fsd)); ys = y[:n] - y[:n].mean(); t = np.arange(n) / fsd
    X = np.abs(np.fft.rfft(ys, 4 * K * len(ys))) ** 2
    df = fsd / (4 * K * len(ys))
    fg = np.arange(28.5, 30.5, 1 / (4 * K * T))
    S = sum(X[np.rint(k * fg / df).astype(int)] for k in range(1, K + 1))
    f0 = fg[np.argmax(S)]
    d, h = 1 / (2 * K * T), 1e-3 / (K * T)
    a, b = f0 - d, f0 + d
    while g(t, ys, a, h) * g(t, ys, b, h) > 0: a, b = a - d / 2, b + d / 2
    fs_, hs, ns = secante(t, ys, a, b, h)
    fb, hb, nb = biseccion(t, ys, a, b, h)
    fh, hh, nh = hibrido(t, ys, a, b, h)
    return dict(T=T, n=n, df=1/T, f0=f0, a=a, b=b, f_sec=fs_, f_bis=fb, h=h, f_hib=fh,
                hist_hib=hh, nev_hib=nh, hist_sec=hs, hist_bis=hb, nev_sec=ns, nev_bis=nb, t=t, xs=ys)

# Datos y Verificación
mat = sio.loadmat("Datos.mat")
x, RPM_TAG = mat["X097_DE_time"].ravel().astype(float), float(mat["X097RPM"].ravel()[0])
N = len(x); R = {}
print(f"N = {N}, duración = {N/FS:.3f} s, RPM en archivo = {RPM_TAG:.0f} -> {RPM_TAG/60:.4f} Hz")

n2 = int(2 * FS); A2 = matriz(np.arange(n2) / FS, 29.95); x2 = x[:n2] - x[:n2].mean()
c_ref = np.linalg.lstsq(A2, x2, rcond=None)[0]
R["verificacion"] = dict(
    err_qr=float(np.linalg.norm(mc_qr(A2, x2)[0] - c_ref) / np.linalg.norm(c_ref)),
    err_normales=float(np.linalg.norm(mc_normales(A2, x2) - c_ref) / np.linalg.norm(c_ref)),
    err_cholesky_vs_numpy=float(np.abs(cholesky(A2.T @ A2) - np.linalg.cholesky(A2.T @ A2)).max()))
print("Verificación:", R["verificacion"])

# Actividad 4
FSD = FS / 10; y = ss.decimate(x, 10, ftype="fir", zero_phase=True); T_full = len(y) / FSD
t0 = time.perf_counter(); full = estimar_fr(y, T_full, FSD); dt_full = time.perf_counter() - t0
f_hat, td, yd = full["f_sec"], full["t"], full["xs"]
t, xs = np.arange(N) / FS, x - x.mean()
print(f"\nSeñal completa: f0 (suma armónica) = {full['f0']:.5f} Hz, secante = {f_hat:.6f} Hz "
      f"({len(full['hist_sec'])-2} it, {full['nev_sec']} eval. de J), "
      f"bisección = {full['f_bis']:.6f} Hz ({len(full['hist_bis'])} it, {full['nev_bis']} eval.), "
      f"híbrido = {full['f_hib']:.6f} Hz ({len(full['hist_hib'])} it, {full['nev_hib']} eval.)")

extras = [c * f_hat for c in FALLAS.values()]
Af = matriz(t, f_hat, extras); coef, Jf = mc_qr(Af, xs)
amp = lambda i: float(np.hypot(coef[1 + 2 * i], coef[2 + 2 * i]))
fase = lambda i: float(np.degrees(np.arctan2(-coef[2 + 2 * i], coef[1 + 2 * i])))
arm = [dict(k=k, f=k * f_hat, A=amp(k - 1), fase=fase(k - 1)) for k in range(1, K + 1)]
linea = dict(f=LINEA, A=amp(K))
falla = [dict(nombre=nm, f=c * f_hat, A=amp(K + 1 + j)) for j, (nm, c) in enumerate(FALLAS.items())]
res = xs - Af @ coef

piso = float(np.median([np.hypot(*mc_qr(np.column_stack([np.ones_like(t), np.cos(2*np.pi*fv*t), np.sin(2*np.pi*fv*t)]), xs)[0][1:])
       for fv in np.random.default_rng(0).uniform(15, 470, 40)
       if min(abs(fv - k * f_hat) for k in range(1, 17)) >= 2 and min(abs(fv - e) for e in extras + [60, 120, 180, 240]) >= 2]))

R["act4"] = dict(f0=full["f0"], f_secante=f_hat, f_biseccion=full["f_bis"], rpm=60*f_hat, rpm_tag=RPM_TAG,
                 it_sec=len(full["hist_sec"])-2, it_bis=len(full["hist_bis"]), nev_sec=full["nev_sec"], nev_bis=full["nev_bis"],
                 f_hibrido=full["f_hib"], it_hib=len(full["hist_hib"]), nev_hib=full["nev_hib"], armonicos=arm, linea60=linea,
                 fallas=falla, piso=piso, var_explicada=float(1 - res @ res / (xs @ xs)),
                 rms_senal=float(np.sqrt(xs @ xs / len(xs))), rms_res=float(np.sqrt(res @ res / len(res))),
                 tiempo_total_s=dt_full, h=full["h"], bracket=[full["a"], full["b"]])

print("\nArmónicos (amplitud en unidades del registro):")
for a in arm: print(f"  {a['k']:2d}x  {a['f']:8.3f} Hz  A = {a['A']:.3e}")
print(f"  Línea 60 Hz A = {linea['A']:.3e}")
for fl in falla: print(f"  {fl['nombre']:9s} {fl['f']:8.3f} Hz  A = {fl['A']:.3e}  ({fl['A']/piso:.1f} x piso)")
print(f"  Piso de ruido (mediana de 40 frecuencias vacías) = {piso:.2e}\n  Varianza explicada por el modelo = {R['act4']['var_explicada']*100:.2f} %")

# Actividad 5
f_tag = RPM_TAG / 60
R["act5_referencias"] = dict(f_tag=f_tag, f_fft_pad_1x=float(fft_pico(xs, FS, 25, 35, 16)),
                             f_fft_pad_12x=float(fft_pico(xs, FS, 350, 370, 16) / 12),
                             f_fft_sin_pad_1x=float(fft_pico(xs, FS, 25, 35)), df_full=FS / N)
print("\nReferencias:", R["act5_referencias"])

tabla_T = [dict(T=T, df=r["df"], f_fft=float(fft_pico(x[:int(T*FS)] - x[:int(T*FS)].mean(), FS, 25, 35)),
                f_sec=r["f_sec"], f_bis=r["f_bis"], f_hib=r["f_hib"], it=len(r["hist_sec"])-2, err_vs_full=abs(r["f_sec"]-f_hat))
           for T in [0.25, 0.5, 1, 2, 5, 10, T_full] for r in [estimar_fr(y, T, FSD)]]

ven = [estimar_fr(y[i * 2400:(i + 1) * 2400], 2, FSD) for i in range(len(y) // 2400)]
f_ventanas = [r["f_hib"] for r in ven]
R["act5_ventanas_detalle"] = [dict(i=i, f0=r["f0"], a=r["a"], b=r["b"], sec=r["f_sec"], bis=r["f_bis"], hib=r["f_hib"],
    it_sec=len(r["hist_sec"])-2, it_bis=len(r["hist_bis"]), it_hib=len(r["hist_hib"]), sec_fuera=not (r["a"] <= r["f_sec"] <= r["b"])) for i, r in enumerate(ven)]
for d in R["act5_ventanas_detalle"]: print("  ventana", d)
R["act5_T"] = tabla_T
R["act5_ventanas2s"] = dict(media=float(np.mean(f_ventanas)), desv=float(np.std(f_ventanas, ddof=1)),
                            minimo=float(min(f_ventanas)), maximo=float(max(f_ventanas)), n=len(f_ventanas))
print("\nSensibilidad a T:")
for r in tabla_T: print(f"  T={r['T']:6.2f}s  df={r['df']:.4f}  FFT={r['f_fft']:.4f}  secante={r['f_sec']:.5f}  |err|={r['err_vs_full']:.2e}  it={r['it']}")
print("Ventanas de 2 s:", R["act5_ventanas2s"])

tabla_c = []
for T in [0.02, 0.05, 0.1, 0.25, 0.5, 1, 2, 5, 20]:
    n = int(T * FS); xx = x[:n] - x[:n].mean(); A = matriz(np.arange(n) / FS, f_hat, extras)
    s = np.linalg.svd(A, compute_uv=False); kA = s[0] / s[-1]; cref = np.linalg.lstsq(A, xx, rcond=None)[0]
    try: en = np.linalg.norm(mc_normales(A, xx) - cref) / np.linalg.norm(cref)
    except np.linalg.LinAlgError: en = float("nan")
    tabla_c.append(dict(T=T, condA=kA, condG=kA**2, err_qr=np.linalg.norm(mc_qr(A, xx)[0] - cref) / np.linalg.norm(cref), err_normales=en))
R["act5_cond"] = tabla_c
print("\nCondicionamiento (modelo con 2x y 60 Hz + frecuencias de falla):")
for r in tabla_c: print(f"  T={r['T']:5.2f}s  k(A)={r['condA']:.2e}  k(A^TA)={r['condG']:.2e}  err QR={r['err_qr']:.1e}  err normales={r['err_normales']:.1e}")

A = matriz(t, f_hat); p = A.shape[1]
t0 = time.perf_counter(); mc_qr(A, xs); tq = time.perf_counter() - t0
t0 = time.perf_counter(); mc_normales(A, xs); tn = time.perf_counter() - t0
t0 = time.perf_counter(); np.fft.rfft(xs * np.hanning(N), 16 * N); tf = time.perf_counter() - t0
R["act5_costo"] = dict(N=N, p=p, flops_qr=2*N*p**2 - 2*p**3/3, flops_normales=N*p**2 + p**3/3, t_qr=tq, t_normales=tn, t_fft_pad16=tf)
print("\nCosto:", R["act5_costo"])

e_sec = np.abs(np.array(full["hist_sec"]) - f_hat); e_sec = e_sec[e_sec > 1e-12]
R["act5_orden_secante"] = [float(np.log(e_sec[i+1]/e_sec[i]) / np.log(e_sec[i]/e_sec[i-1])) for i in range(1, len(e_sec)-1)]
R["act5_orden_biseccion_razon"] = float(np.mean(np.diff(np.log(np.abs(np.array(full["hist_bis"][:20]) - f_hat)))))
co, cd = mc_qr(A, xs)[0], mc_qr(matriz(td, f_hat), yd)[0]
ao, ad = np.hypot(co[1::2], co[2::2]), np.hypot(cd[1::2], cd[2::2])
R["act5_diezmado_err_amp_rel_max"] = float(np.max(np.abs(ad - ao) / ao))
print("Diferencia relativa máx. de amplitudes (diezmada vs original):", R["act5_diezmado_err_amp_rel_max"])
print("Orden observado secante:", R["act5_orden_secante"])

# Figuras
guardar = lambda fig, nom: (fig.tight_layout(), fig.savefig(f"figuras/{nom}.pdf"), fig.savefig(f"figuras/{nom}.png"), plt.close(fig))

ff = np.linspace(f_hat - 0.006, f_hat + 0.006, 121)
Jv = np.array([mc_qr(matriz(td, f), yd)[1] for f in ff]); u = (ff - f_hat) * 1e3
fig, ax = plt.subplots(2, 1, figsize=(3.4, 3.0), sharex=True)
ax[0].plot(u, Jv / Jv.max(), color=C1); ax[0].axvline(0, color=C2, ls="--", lw=.8)
ax[0].axvline((f_tag - f_hat) * 1e3, color=C3, ls=":", lw=1, label="tacómetro (1796 rpm)"); ax[0].set_ylabel(r"$J(f)/J_{\max}$"); ax[0].legend(fontsize=6)
gv = np.gradient(Jv, ff); hs = np.array(full["hist_sec"])
ax[1].plot(u, gv / np.abs(gv).max(), color=C1); ax[1].axhline(0, color="k", lw=.5); ax[1].plot((hs - f_hat) * 1e3, 0 * hs, "o", ms=3, color=C2, label="iteraciones secante")
ax[1].set_xlabel(rf"$f-\hat f$ (mHz),  $\hat f$ = {f_hat:.4f} Hz"); ax[1].set_ylabel(r"$g(f)=J'(f)$ (norm.)"); ax[1].legend(fontsize=6)
guardar(fig, "fig_J_g")

fig, ax = plt.subplots(figsize=(3.4, 2.2))
for k, mk, col, lbl in [("hist_sec", "o-", C2, "secante"), ("hist_bis", "s-", C1, "bisección"), ("hist_hib", "^-", C3, "secante con salvaguarda")]:
    e = np.abs(np.array(full[k]) - f_hat)
    ax.semilogy(range(len(e)), np.maximum(e, 1e-13), mk, ms=2 if k=="hist_bis" else 3, color=col, label=lbl)
ax.set_xlabel("iteración"); ax.set_ylabel(r"$|f_k-\hat f|$ (Hz)"); ax.legend(fontsize=7)
guardar(fig, "fig_convergencia")

fig, ax = plt.subplots(figsize=(3.4, 2.6))
TT = np.array([r["T"] for r in tabla_T])
ax.loglog(TT, [abs(r["f_fft"] - f_tag) for r in tabla_T], "s-", ms=3, color=C1, label="pico FFT 1x (25-35 Hz)")
ax.loglog(TT, [abs(r["f_hib"] - f_tag) for r in tabla_T], "o-", ms=3, color=C2, label="MC-QR + secante (12 armónicos)")
ax.loglog(TT, 0.5 / TT, ":", color="gray", label=r"$\Delta f/2 = 1/(2T)$")
ax.axhline(1 / 120, color=C3, ls="--", lw=.8, label="redondeo del tacómetro (0.5 rpm)")
ax.set_xlabel("duración T (s)"); ax.set_ylabel(r"$|f_r-f_{tac}|$ (Hz)")
ax.legend(fontsize=5.5, ncol=2, loc="lower center", bbox_to_anchor=(0.5, 1.0), frameon=False)
guardar(fig, "fig_T")

fig, ax = plt.subplots(figsize=(3.4, 2.3))
tc = [r for r in tabla_c if r["condA"] < 1e12]; Tc = [r["T"] for r in tc]
ax.loglog(Tc, [r["err_qr"] for r in tc], "o-", ms=3, color=C2, label="QR Householder")
ax.loglog(Tc, [r["err_normales"] for r in tc], "s-", ms=3, color=C1, label="Ec. normales + Cholesky")
ax2 = ax.twinx(); ax2.loglog(Tc, [r["condA"] for r in tc], "--", color="gray", lw=.8); ax2.set_ylabel(r"$\kappa(A)$ (gris)"); ax2.grid(False)
ax.set_xlabel("duración T (s)"); ax.set_ylabel("error relativo coef."); ax.legend(fontsize=6)
guardar(fig, "fig_cond")

limpiar = lambda o: {k: limpiar(v) for k, v in o.items()} if isinstance(o, dict) else ([limpiar(v) for v in o] if isinstance(o, list) else (float(o) if isinstance(o, np.floating) else o))
with open("resultados_4_5.json", "w") as fh: json.dump(limpiar(R), fh, indent=1)
print("\nListo: figuras/ y resultados_4_5.json")