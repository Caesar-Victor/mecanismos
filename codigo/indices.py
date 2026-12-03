"""
Índices de desempenho da fresadora 3-P_PaPa ao longo do espaço de trabalho
(PMR 5245).

Índices calculados em cada ponto viável:
  - condicionamento e manipulabilidade do jacobiano dos atuadores (J = I);
  - afastamento das singularidades das cadeias passivas, min_i |sin(gamma_i)|;
  - rigidez da plataforma na direção de cada atuador, k_i, e deslocamento da
    plataforma sob a força de corte, delta = F_c / min_i k_i.

Modelo de rigidez (limite superior da rigidez real):
  - como J = I e a plataforma só se translada, a carga na direção e_i é
    suportada pela cadeia i; a rigidez da cadeia é a de duas parcelas em série:
    a do atuador (fuso, castanha e mancais, k_ATUADOR) e a do braço passivo;
  - o braço passivo (dois paralelogramos em série, de comprimentos a e b e
    ângulo relativo gamma) é carregado por uma força perpendicular ao seu plano
    aplicada na fixação da plataforma; cada paralelogramo é tratado como duas
    barras de metalon em paralelo (flexão EI e torção GJ). Por Castigliano, a
    flexibilidade é
        c = b^3/(3EI') + [(a+b cos g)^3 - (b cos g)^3]/(3EI') + a b^2 sin^2 g/(GJ'),
    com EI' = 2 EI e GJ' = 2 GJ;
  - desprezam-se a flexibilidade das juntas (rolamentos), dos guias e da base,
    e os momentos sobre a plataforma.
Dimensões em mm; rigidezes em N/um.
"""
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import massas
import espaco_trabalho as et
from modelo_cinematico import cinematica_inversa, jacobiano_numerico

G_ACO = 80e9            # Pa
K_ATUADOR = 25e6        # N/m (25 N/um): fuso, castanha e mancais (estimado)
F_C = 200.0             # N, força de corte de projeto
IMAGENS_DIR = Path(__file__).resolve().parent.parent / "imagens"


def propriedades_perfil(perfil=None):
    """EI e GJ (N.m2) do metalon (largura no plano, altura na direção do atuador, espessura)."""
    b, h, e = perfil or massas.PERFIL_MANIVELA
    EI = massas.E_ACO * massas.inercia_metalon(b, h, e) * 1e-12
    Am = (b - e) * (h - e)                       # mm2, área média da parede
    pm = 2.0 * ((b - e) + (h - e))               # mm, perímetro médio
    J = 4.0 * Am**2 * e / pm * 1e-12             # m4 (seção fechada de parede fina)
    return EI, G_ACO * J


def flexibilidade_braco(a, b, gamma, EI, GJ):
    """Flexibilidade (m/N) do braço passivo sob força normal ao seu plano."""
    a, b = a * 1e-3, b * 1e-3
    EIe, GJe = 2.0 * EI, 2.0 * GJ
    cg, sg = np.cos(gamma), np.sin(gamma)
    flex = b**3 / (3 * EIe) + ((a + b * cg)**3 - (b * cg)**3) / (3 * EIe)
    tors = a * b**2 * sg**2 / GJe
    return flex + tors


def indices_ponto(p, par, EI, GJ, k_atuador=K_ATUADOR):
    s, phi, psi, gam, ok = cinematica_inversa(p, par)
    c_arm = np.array([flexibilidade_braco(par.a, par.b, gam[i], EI, GJ) for i in range(3)])
    k = 1.0 / (1.0 / k_atuador + c_arm)            # N/m
    return k, np.abs(np.sin(gam)).min()


def mapear(par, passo=15.0, perfil=None, k_atuador=K_ATUADOR):
    EI, GJ = propriedades_perfil(perfil)
    xs = np.arange(0, 300 + 1e-9, passo)
    ys = np.arange(0, 300 + 1e-9, passo)
    zs = np.arange(0, 150 + 1e-9, passo)
    K = np.full((len(xs), len(ys), len(zs), 3), np.nan)
    SG = np.full((len(xs), len(ys), len(zs)), np.nan)
    for ix, x in enumerate(xs):
        for iy, y in enumerate(ys):
            for iz, z in enumerate(zs):
                p = np.array([x, y, z])
                if et.avaliar(p, par)[0]:
                    K[ix, iy, iz], SG[ix, iy, iz] = indices_ponto(p, par, EI, GJ, k_atuador)
    return xs, ys, zs, K, SG


def resumo(K, SG):
    kmin = np.full(K.shape[:3], np.nan)
    valid = np.any(np.isfinite(K), axis=3)
    kmin[valid] = np.nanmin(K[valid], axis=1)
    delta = F_C / kmin * 1e6                      # um
    return kmin, delta


if __name__ == "__main__":
    par = et.carregar_geometria()
    EI, GJ = propriedades_perfil()
    print(f"EI = {EI:.0f} N.m2, GJ = {GJ:.0f} N.m2 (perfil {massas.PERFIL_MANIVELA})")

    # condicionamento e manipulabilidade: J = I
    desvio = np.abs(jacobiano_numerico(np.array([150.0, 150.0, 75.0]), par) - np.eye(3)).max()
    print(f"J - I (centro): {desvio:.1e}; condicionamento = 1, manipulabilidade = 1")

    xs, ys, zs, K, SG = mapear(par)
    kmin, delta = resumo(K, SG)
    print(f"pontos viáveis: {np.isfinite(kmin).sum()}")
    for i, nome in enumerate("XYZ"):
        ki = K[..., i] * 1e-6
        print(f"k_{nome}: mín {np.nanmin(ki):.2f}, média {np.nanmean(ki):.2f}, máx {np.nanmax(ki):.2f} N/um")
    print(f"k mínimo: {np.nanmin(kmin) * 1e-6:.2f} N/um; deslocamento sob 200 N: "
          f"máx {np.nanmax(delta):.1f} um, média {np.nanmean(delta):.1f} um, mín {np.nanmin(delta):.1f} um")
    print(f"menor |sin gamma|: {np.nanmin(SG):.3f}; média {np.nanmean(SG):.3f}")
    # direção mais flexível
    idx = np.nanargmax(delta)
    pos = np.unravel_index(idx, delta.shape)
    print("ponto mais flexível:", xs[pos[0]], ys[pos[1]], zs[pos[2]], "eixo", "XYZ"[int(np.argmin(K[pos]))])

    # sensibilidade ao perfil
    print("\nSensibilidade ao perfil (deslocamento máx. sob 200 N, um):")
    for perfil in [(30.0, 30.0, 1.5), (40.0, 80.0, 2.0), (40.0, 80.0, 3.0), (50.0, 100.0, 3.0), (60.0, 120.0, 3.0)]:
        _, _, _, Kp, _ = mapear(par, passo=30.0, perfil=perfil)
        km = np.full(Kp.shape[:3], np.nan)
        valid = np.any(np.isfinite(Kp), axis=3)
        km[valid] = np.nanmin(Kp[valid], axis=1)
        if np.any(np.isfinite(km)):
            print(f"  {perfil}: {np.nanmax(F_C / km * 1e6):.1f}")
        else:
            print(f"  {perfil}: sem pontos viáveis")

    # figura: deslocamento e afastamento das singularidades em cortes z
    kz = [0.0, 75.0, 150.0]
    iz = [int(np.argmin(np.abs(zs - z))) for z in kz]
    fig, eixos = plt.subplots(2, 3, figsize=(11, 6.6), sharex=True, sharey=True)
    ext = [xs[0], xs[-1], ys[0], ys[-1]]
    vmax_d, vmin_s = np.nanmax(delta), np.nanmin(SG)
    for c, (k, z) in enumerate(zip(iz, kz)):
        im1 = eixos[0, c].imshow(delta[:, :, k].T, origin="lower", extent=ext, cmap="viridis",
                                 vmin=np.nanmin(delta), vmax=vmax_d)
        im2 = eixos[1, c].imshow(SG[:, :, k].T, origin="lower", extent=ext, cmap="plasma",
                                 vmin=vmin_s, vmax=1.0)
        eixos[0, c].set_title(f"$z={z:.0f}$ mm")
        eixos[1, c].set_xlabel("$x$ (mm)")
    eixos[0, 0].set_ylabel("$y$ (mm)")
    eixos[1, 0].set_ylabel("$y$ (mm)")
    fig.colorbar(im1, ax=eixos[0, :], shrink=0.85, label=r"deslocamento sob 200 N ($\mu$m)")
    fig.colorbar(im2, ax=eixos[1, :], shrink=0.85, label=r"$\min_i|\sin\gamma_i|$")
    IMAGENS_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(IMAGENS_DIR / "fig_indices.png", dpi=200, bbox_inches="tight")
    print(f"imagem PNG salva em {IMAGENS_DIR}: fig_indices.png")
    print(f"|sin gamma| máx: {np.nanmax(SG):.3f}")