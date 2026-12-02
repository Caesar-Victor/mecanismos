"""
Figuras do mecanismo 3-P_PaPa (PMR 5245):
  fig_maquina   - perspectiva da arquitetura em uma posição da plataforma;
  fig_pecas     - esquema das peças (cursor, elo L1, manivela, plataforma);
  fig_trajeto   - trajeto de exemplo (bolso em zigue-zague): caminho, coordenadas
                  dos atuadores, afastamento das singularidades e forças.

Usa as dimensões de espaco_trabalho.sintetizar_parametros() e os modelos
cinemático e dinâmico (mesma pasta).
"""
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Circle

import massas
import espaco_trabalho as et
from modelo_cinematico import E, plano, cinematica_inversa
from modelo_dinamico import (params_em_metros, params_din_de_perfis, forca_atuadores,
                             gravidade_media_z, mola_gas)

W_PA = 100.0   # mm, distância entre as manivelas de cada paralelogramo
COR = ["#c0392b", "#1f77b4", "#2e8b57"]   # cadeias X, Y, Z
IMAGENS_DIR = Path(__file__).resolve().parent.parent / "imagens"


def _salvar_png(fig, nome):
    IMAGENS_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(IMAGENS_DIR / f"{nome}.png", dpi=200)


def _barras(ax, A, C, n, cor, lw=2.0):
    """Paralelogramo entre A e C: duas barras deslocadas de +-W/2 ao longo de n."""
    h = 0.5 * W_PA * n
    ax.plot(*zip(A + h, C + h), color=cor, lw=lw)
    ax.plot(*zip(A - h, C - h), color=cor, lw=lw)
    ax.plot(*zip(A - h, A + h), color=cor, lw=lw * 0.7)
    ax.plot(*zip(C - h, C + h), color=cor, lw=lw * 0.7)


def figura_maquina(par, p, nome="fig_maquina"):
    B, L1, P, (s, phi, psi, gam, ok) = et.pontos_cadeia(p, par)
    fig = plt.figure(figsize=(8.5, 7.5))
    ax = fig.add_subplot(111, projection="3d")
    # caixa de usinagem
    for z in (0, 150):
        ax.plot([0, 300, 300, 0, 0], [0, 0, 300, 300, 0], [z] * 5, "k--", lw=0.8)
    for x, y in ((0, 0), (300, 0), (300, 300), (0, 300)):
        ax.plot([x, x], [y, y], [0, 150], "k--", lw=0.8)
    for i in range(3):
        u, v = plano(i)
        # trilho
        a0 = par.c[i] + par.s_lim[i, 0] * E[i]
        a1 = par.c[i] + par.s_lim[i, 1] * E[i]
        ax.plot(*zip(a0, a1), color="0.45", lw=5, solid_capstyle="butt")
        # cursor
        ax.scatter(*B[i], color=COR[i], s=70, marker="s", zorder=5)
        # braços (paralelogramos)
        n1 = -np.sin(phi[i]) * E[u] + np.cos(phi[i]) * E[v]
        n2 = -np.sin(psi[i]) * E[u] + np.cos(psi[i]) * E[v]
        _barras(ax, B[i], L1[i], n1, COR[i])
        _barras(ax, L1[i], P[i], n2, COR[i])
        ax.scatter(*P[i], color=COR[i], s=25, zorder=5)
    # plataforma (caixa que contém as fixações) e ferramenta
    lo, hi = P.min(axis=0), P.max(axis=0)
    xs, ys, zs = [lo[0], hi[0]], [lo[1], hi[1]], [lo[2], hi[2]]
    for x in xs:
        for y in ys:
            ax.plot([x, x], [y, y], zs, color="0.2", lw=1)
    for z in zs:
        ax.plot([xs[0], xs[1], xs[1], xs[0], xs[0]], [ys[0], ys[0], ys[1], ys[1], ys[0]], [z] * 5,
                color="0.2", lw=1)
    ax.plot([p[0], p[0]], [p[1], p[1]], [p[2], lo[2]], color="k", lw=3)
    ax.scatter(*p, color="k", s=30, zorder=6)
    ax.set_xlabel("$x$ (mm)"); ax.set_ylabel("$y$ (mm)"); ax.set_zlabel("$z$ (mm)")
    ax.set_xlim(-100, 400); ax.set_ylim(-250, 450); ax.set_zlim(-300, 350)
    ax.set_box_aspect((500, 700, 650))
    ax.view_init(elev=24, azim=-58)
    from matplotlib.lines import Line2D
    ax.legend([Line2D([0], [0], color=c, lw=2) for c in COR] + [Line2D([0], [0], color="0.45", lw=5)],
              ["cadeia $X$", "cadeia $Y$", "cadeia $Z$", "trilhos"], loc="upper left", fontsize=8)
    fig.tight_layout()
    _salvar_png(fig, nome)
    plt.close(fig)


def cota(ax, p0, p1, txt, off=(0, 0)):
    ax.annotate("", xy=p1, xytext=p0, arrowprops=dict(arrowstyle="<->", lw=0.8))
    ax.text((p0[0] + p1[0]) / 2 + off[0], (p0[1] + p1[1]) / 2 + off[1], txt, ha="center", va="center", fontsize=8,
            bbox=dict(fc="white", ec="none", pad=0.5))


def figura_pecas(par, nome="fig_pecas"):
    fig, eixos = plt.subplots(2, 2, figsize=(9.5, 8))
    b, h, e = massas.PERFIL_MANIVELA
    # (a) cursor
    ax = eixos[0, 0]
    ax.add_patch(Rectangle((0, 0), 150, 100, fc="0.85", ec="k"))
    for y in (15, 70):
        ax.add_patch(Rectangle((20, y), 110, 15, fc="#9ecae1", ec="k"))   # blocos de guia
    ax.add_patch(Circle((75, 50), 14, fc="white", ec="k"))                # castanha
    cota(ax, (0, -12), (150, -12), "150"); cota(ax, (-12, 0), (-12, 100), "100")
    ax.text(75, 50, "castanha", ha="center", fontsize=7)
    ax.set_title("(a) Cursor: chapa de aço $150\\times100\\times8$ mm,\ndois blocos de guia e castanha do fuso", fontsize=9)
    ax.set_xlim(-30, 180); ax.set_ylim(-30, 120)
    # (b) elo L1
    ax = eixos[0, 1]
    ax.add_patch(Rectangle((0, 0), 120, 100, fc="0.85", ec="k"))
    for (x, y) in ((12, 12), (12, 88), (108, 12), (108, 88)):
        ax.add_patch(Circle((x, y), 5, fc="white", ec="k"))
    cota(ax, (0, -12), (120, -12), "120"); cota(ax, (-12, 0), (-12, 100), "100")
    cota(ax, (12, 108), (12, 108), "")
    ax.text(60, 50, "furos dos pinos\ndos paralelogramos", ha="center", fontsize=7)
    ax.set_title("(b) Elo $L_1$: chapa de aço $120\\times100\\times6$ mm", fontsize=9)
    ax.set_xlim(-30, 150); ax.set_ylim(-30, 120)
    # (c) manivela
    ax = eixos[1, 0]
    L = par.a
    ax.add_patch(Rectangle((0, 70), L, h, fc="0.85", ec="k")) if False else None
    ax.add_patch(Rectangle((0, 60), L, 40, fc="0.85", ec="k"))
    for x in (12, L - 12):
        ax.add_patch(Circle((x, 80), 5, fc="white", ec="k"))
    cota(ax, (0, 50), (L, 50), f"{L:.0f} (braço $a$); {par.b:.0f} (braço $b$)")
    # seção
    sx, sy = L * 0.5 - b / 2, 0
    ax.add_patch(Rectangle((sx - 20, -120), b, h, fc="0.85", ec="k"))
    ax.add_patch(Rectangle((sx - 20 + e, -120 + e), b - 2 * e, h - 2 * e, fc="white", ec="k"))
    ax.text(sx + 40, -80, f"seção {b:.0f}$\\times${h:.0f}$\\times${e:.1f} mm\n(altura de {h:.0f} mm\nna direção do atuador)", fontsize=7)
    ax.set_title("(c) Manivela: metalon retangular de aço", fontsize=9)
    ax.set_xlim(-30, L + 30); ax.set_ylim(-130, 120)
    # (d) plataforma
    ax = eixos[1, 1]
    ax.add_patch(Rectangle((0, 0), 150, 150, fc="0.85", ec="k"))
    ax.add_patch(Circle((75, 75), 25, fc="white", ec="k"))
    ax.add_patch(Circle((75, 75), 22, fc="white", ec="k", ls="--"))
    for (x, y) in ((20, 15), (130, 15), (75, 135)):
        ax.add_patch(Rectangle((x - 15, y - 5), 30, 10, fc="#9ecae1", ec="k"))
    cota(ax, (0, -12), (150, -12), "150"); cota(ax, (-12, 0), (-12, 150), "150")
    ax.text(75, 75, "tubo\n$\\varnothing50\\times3$", ha="center", va="center", fontsize=7)
    ax.text(75, 115, "acopladores (3)", ha="center", fontsize=7)
    ax.set_title("(d) Plataforma: chapa de aço $150\\times150\\times8$ mm,\nalojamento do fuso e acopladores", fontsize=9)
    ax.set_xlim(-30, 180); ax.set_ylim(-30, 175)
    for ax in eixos.ravel():
        ax.set_aspect("equal"); ax.axis("off")
    fig.tight_layout()
    _salvar_png(fig, nome)
    plt.close(fig)


def trajeto():
    """Bolso em zigue-zague: mergulho, linhas em x a avanço de 5 m/min, retirada. (mm, s)"""
    v_av, v_mer = 5000.0 / 60.0, 50.0
    pts = [(60, 100, 150), (60, 100, 100)]
    y = 100
    x_ini, x_fim = 60, 200
    sentido = 1
    for k in range(5):
        pts.append((x_fim if sentido > 0 else x_ini, y, 100))
        if k < 4:
            y += 20
            pts.append((x_fim if sentido > 0 else x_ini, y, 100))
        sentido *= -1
    pts.append((pts[-1][0], pts[-1][1], 150))
    pts = np.array(pts, float)
    dt = 0.01
    t_all, p_all = [], []
    t0 = 0.0
    for a_, b_ in zip(pts[:-1], pts[1:]):
        L = np.linalg.norm(b_ - a_)
        v = v_mer if abs(b_[2] - a_[2]) > 1e-9 else v_av
        n = max(int(round(L / v / dt)), 2)
        f = np.linspace(0, 1, n, endpoint=False)[:, None]
        p_all.append(a_ + f * (b_ - a_))
    p_all.append(pts[-1][None, :])
    p = np.vstack(p_all)
    # suavização (limita as acelerações nos cantos)
    jan = 31
    ker = np.ones(jan) / jan
    pad = np.vstack([np.repeat(p[:1], jan, 0), p, np.repeat(p[-1:], jan, 0)])
    ps = np.column_stack([np.convolve(pad[:, k], ker, mode="same") for k in range(3)])[jan:-jan]
    t = np.arange(len(ps)) * dt
    return t, ps


def figura_trajeto(par, nome="fig_trajeto", F_corte=50.0):
    t, p = trajeto()
    v = np.gradient(p, t, axis=0) * 1e-3      # m/s
    a = np.gradient(v, t, axis=0)             # m/s2
    parm = params_em_metros(par)
    pd = params_din_de_perfis(par.a, par.b)
    gm = gravidade_media_z(parm, pd)[0]
    F1 = round(gm / (1.0 + 0.35 / 2.0) / 10.0) * 10.0
    mola = mola_gas(F1)
    s = np.zeros((len(t), 3)); sg = np.zeros((len(t), 3)); F = np.zeros((len(t), 3))
    for k in range(len(t)):
        sk, phi, psi, gam, ok = cinematica_inversa(p[k], par)
        s[k] = sk; sg[k] = np.abs(np.sin(gam))
        vh = np.array([v[k, 0], v[k, 1], 0.0])
        fc = np.zeros(3)
        if abs(p[k, 2] - 100.0) < 1.0 and np.linalg.norm(vh) > 1e-3:
            fc = -F_corte * vh / np.linalg.norm(vh)            # força do material sobre a ferramenta
        fm = np.array([0.0, 0.0, mola(p[k] * 1e-3)])              # mola em função de z (m)
        F[k] = forca_atuadores(p[k] * 1e-3, v[k], a[k], fc + fm, parm, pd)[0]
    fig, ax = plt.subplots(2, 2, figsize=(10.5, 7.2))
    a0 = ax[0, 0]
    a0.add_patch(Rectangle((60, 100), 140, 80, fill=False, ec="0.5", ls="--"))
    a0.plot(p[:, 0], p[:, 1], "k", lw=1.2)
    a0.plot(p[0, 0], p[0, 1], "go"); a0.plot(p[-1, 0], p[-1, 1], "rs")
    a0.set_xlabel("$x$ (mm)"); a0.set_ylabel("$y$ (mm)"); a0.set_aspect("equal")
    a0.set_title("(a) Caminho da ferramenta (vista superior)", fontsize=9)
    a1 = ax[0, 1]
    for i, n in enumerate("XYZ"):
        a1.plot(t, s[:, i] - s[0, i], color=COR[i], label=f"$s_{n}$")
    a1.set_xlabel("$t$ (s)"); a1.set_ylabel("deslocamento do atuador (mm)"); a1.legend(fontsize=8)
    a1.set_title("(b) Coordenadas dos atuadores", fontsize=9)
    a2 = ax[1, 0]
    for i, n in enumerate("XYZ"):
        a2.plot(t, sg[:, i], color=COR[i], label=f"cadeia ${n}$")
    a2.axhline(np.sin(et.GAMMA_MIN), color="k", ls=":", lw=1)
    a2.set_xlabel("$t$ (s)"); a2.set_ylabel(r"$|\sin\gamma_i|$"); a2.legend(fontsize=8)
    a2.set_title("(c) Afastamento das singularidades", fontsize=9)
    a3 = ax[1, 1]
    for i, n in enumerate("XYZ"):
        a3.plot(t, F[:, i], color=COR[i], label=f"$F_{n}$")
    a3.set_xlabel("$t$ (s)"); a3.set_ylabel("força do atuador (N)"); a3.legend(fontsize=8)
    a3.set_title(f"(d) Forças nos atuadores (corte de {F_corte:.0f} N, mola de {F1:.0f} N)", fontsize=9)
    fig.tight_layout()
    _salvar_png(fig, nome)
    plt.close(fig)
    return dict(duracao=t[-1], a_max=np.abs(a).max(axis=0), F_max=np.abs(F).max(axis=0),
                sg_min=sg.min(), F1=F1, curso=(s.max(axis=0) - s.min(axis=0)))


if __name__ == "__main__":
    par, _, _ = et.sintetizar_parametros()
    figura_maquina(par, np.array([150.0, 150.0, 75.0]))
    figura_pecas(par)
    r = figura_trajeto(par)
    print(f"imagens PNG salvas em {IMAGENS_DIR}: fig_maquina, fig_pecas, fig_trajeto")
    print(f"trajeto: duração {r['duracao']:.1f} s; |a| máx. {np.round(r['a_max'], 2)} m/s2; "
          f"|F| máx. {np.round(r['F_max'], 1)} N; mínimo |sin gamma| {r['sg_min']:.3f}; "
          f"deslocamentos dos atuadores {np.round(r['curso'], 0)} mm; mola F1 = {r['F1']:.0f} N")
