"""
Síntese paramétrica final da fresadora 3-P_PaPa (PMR 5245).

Executa a síntese paramétrica local a partir da geometria de referência e,
com a geometria selecionada:
  1. verifica o modelo cinemático nos pontos do espaço de trabalho;
  2. levanta o espaço de trabalho e gera a figura PNG fig_espaco_trabalho;
  3. refaz o dimensionamento dos atuadores.

Requer modelo_cinematico.py, modelo_dinamico.py, massas.py e espaco_trabalho.py
na mesma pasta.
"""
import copy
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

import espaco_trabalho as et
from modelo_cinematico import (cinematica_inversa, cinematica_direta,
                               residuo_fechamento, jacobiano_numerico)
from modelo_dinamico import (params_em_metros, params_din_de_perfis, dimensionar,
                             gravidade_media_z, mola_gas, matriz_massa)

F_C, PASSO, ETA, CS = 200.0, 0.010, 0.9, 1.5
T_DISP = np.array([1.5, 1.5, 4.25])       # N.m a 500 rpm: NEMA 23 (X, Y) e NEMA 34 (Z)
PROG = 1.35
IMAGENS_DIR = Path(__file__).resolve().parent.parent / "imagens"


def verificar_cinematica(par, xs, ys, zs, mask):
    erro_fk = erro_fech = erro_J = 0.0
    gmin = np.inf
    pts = [(x, y, z) for ix, x in enumerate(xs) for iy, y in enumerate(ys)
           for iz, z in enumerate(zs) if mask[ix, iy, iz]]
    for p in pts[::5]:
        p = np.array(p)
        s, phi, psi, gam, ok = cinematica_inversa(p, par)
        erro_fk = max(erro_fk, np.linalg.norm(cinematica_direta(s, par) - p))
        erro_fech = max(erro_fech, np.abs(residuo_fechamento(p, s, phi, psi, par)).max())
        erro_J = max(erro_J, np.abs(jacobiano_numerico(p, par) - np.eye(3)).max())
        gmin = min(gmin, np.abs(np.sin(gam)).min())
    return erro_fk, erro_fech, erro_J, gmin, len(pts[::5])


def figura(par, nome="fig_espaco_trabalho"):
    """Cortes z = 0, 75 e 150 mm de uma região maior que a caixa de usinagem,
    sem os limites de curso, para mostrar a folga geométrica."""
    ext = copy.deepcopy(par)
    ext.s_lim = np.array([[-1e4, 1e4]] * 3)
    xs = np.arange(-100, 401, 10.0)
    fig, eixos = plt.subplots(1, 3, figsize=(11, 3.8), sharey=True)
    for ax, z in zip(eixos, (0.0, 75.0, 150.0)):
        m = np.zeros((len(xs), len(xs)), bool)
        for i, x in enumerate(xs):
            for j, y in enumerate(xs):
                m[i, j] = et.avaliar(np.array([x, y, z]), ext)[0]
        ax.imshow(m.T, origin="lower", extent=[xs[0] - 5, xs[-1] + 5, xs[0] - 5, xs[-1] + 5],
                  cmap="Greens", vmin=0, vmax=1.6, interpolation="nearest")
        ax.add_patch(Rectangle((0, 0), 300, 300, fill=False, ec="blue", ls="--", lw=1.5))
        ax.set_title(f"$z={z:.0f}$ mm")
        ax.set_xlabel("$x$ (mm)")
        ax.set_aspect("equal")
    eixos[0].set_ylabel("$y$ (mm)")
    fig.tight_layout()
    IMAGENS_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(IMAGENS_DIR / f"{nome}.png", dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    par = et.carregar_geometria()
    info = et.carregar_info()

    # --- 1. espaço de trabalho
    xs, ys, zs, mask, motivos = et.levantar(par, passo=10.0)
    frac, n = et.cobertura(xs, ys, zs, mask)
    print(f"síntese (sintese_otimizacao.py): {info['pontos_ref']}/{info['pontos_total']} -> "
        f"{info['pontos_sint']}/{info['pontos_total']} pontos viáveis "
        f"(seed={info['seed']}; {info['iteracoes']} amostras aleatórias + refino coordenado)")
    print(f"geometria selecionada: a={par.a:.1f}, b={par.b:.1f} mm")
    print("trilhos c (mm):\n", np.round(par.c, 2))
    print("fixações d (mm):\n", np.round(par.d, 2))
    print(f"pontos avaliados: {mask.size}; viáveis: {mask.sum()} ({100 * frac:.2f} %)")
    print("motivos de exclusão:", motivos)

    # --- 2. modelo cinemático nos pontos viáveis
    e_fk, e_fech, e_J, gmin, npts = verificar_cinematica(par, xs, ys, zs, mask)
    print(f"verificação cinemática em {npts} pontos: erro direta {e_fk:.2e} mm, "
          f"fechamento {e_fech:.2e} mm, desvio de J {e_J:.2e}, menor |sin gamma| {gmin:.3f}")

    # --- 3. figura
    figura(par)
    print(f"imagem PNG salva em {IMAGENS_DIR}: fig_espaco_trabalho.png")

    # --- 4. dimensionamento com a geometria final
    parm = params_em_metros(par)
    pd = params_din_de_perfis(par.a, par.b)
    gm, gmin_g, gmax_g = gravidade_media_z(parm, pd)
    F1 = round(gm / (1.0 + (PROG - 1.0) / 2.0) / 10.0) * 10.0
    print(f"\nCarga gravitacional em Z: média {gm:.1f} N (mín. {gmin_g:.1f}, máx. {gmax_g:.1f}); "
          f"mola F1 = {F1:.0f} N, F2 = {F1 * PROG:.0f} N")
    pin, pg, ptot = dimensionar(parm, pd, mola=mola_gas(F1, progressao=PROG))
    F = ptot + F_C
    T = CS * F * PASSO / (2 * np.pi * ETA)
    print("inercial      :", np.round(pin, 1), "N")
    print("gravidade res.:", np.round(pg, 1), "N")
    print("inercial+grav.:", np.round(ptot, 1), "N")
    print("+ corte 200 N :", np.round(F, 1), "N")
    print("torque (cs 1,5):", np.round(T, 2), "N.m; utilização:", np.round(100 * T / T_DISP, 0), "%")
    Mc = matriz_massa(np.array([0.15, 0.15, 0.075]), parm, pd)
    print("massa efetiva :", np.round(np.diag(Mc), 1), "kg")
