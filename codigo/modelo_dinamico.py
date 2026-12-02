"""
Modelo dinâmico da fresadora 3-P_PaPa (PMR 5245).

Usa o modelo cinemático (modelo_cinematico.py, na mesma pasta). Como J = I, a
força generalizada de cada atuador é a força aplicada ao seu cursor, e as
equações de Lagrange com q = s e p = q + constante resultam em

    F = M(p) a + h(p, v) + grad V(p) - f_ext,

com h = (dM/dt) v - grad_p T, T = 1/2 v' M v.  Todas as grandezas em SI
(m, kg, s, N); os parâmetros geométricos do modelo cinemático (mm) são
convertidos por params_em_metros.

Corpos considerados em cada cadeia i:
  cursor      massa m_s, move-se com o atuador
  elo L1      massa m_1, ponta do primeiro braço (translação)
  manivelas   duas por paralelogramo, barras uniformes de densidade linear mu,
              que giram em torno de e_i (primeiro: comprimento a; segundo: b)
  plataforma  massa m_p, inclui o acoplador do segundo paralelogramo
As massas vêm de massas.py (perfis e chapas de mercado) e devem ser
atualizadas com o modelo CAD.
"""
from dataclasses import dataclass
import numpy as np
from modelo_cinematico import Params, E, plano, cinematica_inversa
import massas

G = 9.81


@dataclass
class ParamsDin:
    m_p: float = 3.0    # kg  plataforma (rolamentos, rotor do fuso, ferramenta)
    m_s: float = 2.5    # kg  cursor de cada atuador
    m_1: float = 0.8    # kg  elo L1 de cada cadeia
    mu: float = 1.2     # kg/m  densidade linear das manivelas


def params_din_de_perfis(a_mm=300.0, b_mm=300.0, perfil=None, rho=massas.RHO_ACO) -> "ParamsDin":
    r = massas.estimar(a_mm, b_mm, perfil, rho)
    return ParamsDin(m_p=r["m_p"], m_s=r["m_s"], m_1=r["m_1"], mu=r["mu"])


def params_em_metros(par: Params) -> Params:
    return Params(a=par.a / 1e3, b=par.b / 1e3, c=par.c / 1e3, d=par.d / 1e3,
                  s_lim=par.s_lim / 1e3, sigma=par.sigma.copy())


def _geometria(p, par):
    """Ângulos e vetores auxiliares de cada cadeia."""
    s, phi, psi, gam, ok = cinematica_inversa(p, par)
    return s, phi, psi, ok


def matriz_massa(p, par, pd: ParamsDin):
    s, phi, psi, ok = _geometria(p, par)
    M = pd.m_p * np.eye(3)
    a, b = par.a, par.b
    I1 = pd.mu * a**3 / 12.0
    I2 = pd.mu * b**3 / 12.0
    for i in range(3):
        u, v = plano(i)
        eu, ev = E[u], E[v]
        A = np.array([[-a * np.sin(phi[i]), -b * np.sin(psi[i])],
                      [a * np.cos(phi[i]), b * np.cos(psi[i])]])
        Ainv = np.linalg.inv(A)
        g_phi = np.zeros(3); g_psi = np.zeros(3)
        g_phi[u], g_phi[v] = Ainv[0, 0], Ainv[0, 1]
        g_psi[u], g_psi[v] = Ainv[1, 0], Ainv[1, 1]
        t_phi = -np.sin(phi[i]) * eu + np.cos(phi[i]) * ev
        t_psi = -np.sin(psi[i]) * eu + np.cos(psi[i]) * ev
        Jc = np.outer(E[i], E[i])                       # cursor
        JL1 = Jc + a * np.outer(t_phi, g_phi)           # ponta do 1º braço
        Jm1 = Jc + 0.5 * a * np.outer(t_phi, g_phi)     # CM das manivelas 1
        Jm2 = JL1 + 0.5 * b * np.outer(t_psi, g_psi)    # CM das manivelas 2
        M += pd.m_s * Jc.T @ Jc + pd.m_1 * JL1.T @ JL1
        M += 2 * pd.mu * a * Jm1.T @ Jm1 + 2 * pd.mu * b * Jm2.T @ Jm2
        M += 2 * I1 * np.outer(g_phi, g_phi) + 2 * I2 * np.outer(g_psi, g_psi)
    return M


def energia_potencial(p, par, pd: ParamsDin):
    s, phi, psi, ok = _geometria(p, par)
    a, b = par.a, par.b
    V = pd.m_p * G * p[2]
    for i in range(3):
        u, v = plano(i)
        B = par.c[i] + s[i] * E[i]
        dir1 = np.cos(phi[i]) * E[u] + np.sin(phi[i]) * E[v]
        dir2 = np.cos(psi[i]) * E[u] + np.sin(psi[i]) * E[v]
        L1 = B + a * dir1
        V += G * (pd.m_s * B[2] + pd.m_1 * L1[2]
                  + 2 * pd.mu * a * (B + 0.5 * a * dir1)[2]
                  + 2 * pd.mu * b * (L1 + 0.5 * b * dir2)[2])
    return V


def _grad(f, p, h=1e-6):
    g = np.zeros(3)
    for k in range(3):
        d = np.zeros(3); d[k] = h
        g[k] = (f(p + d) - f(p - d)) / (2 * h)
    return g


def forca_atuadores(p, v, acc, f_ext, par, pd: ParamsDin, h=1e-6):
    """F = M a + h(p,v) + grad V - f_ext  (f_ext: força externa sobre a ferramenta)."""
    p = np.asarray(p, float); v = np.asarray(v, float)
    M = matriz_massa(p, par, pd)
    dM = []
    for k in range(3):
        d = np.zeros(3); d[k] = h
        dM.append((matriz_massa(p + d, par, pd) - matriz_massa(p - d, par, pd)) / (2 * h))
    Mdot = sum(dM[k] * v[k] for k in range(3))
    grad_T = 0.5 * np.array([v @ dM[k] @ v for k in range(3)])
    gradV = _grad(lambda q: energia_potencial(q, par, pd), p)
    F = M @ np.asarray(acc, float) + Mdot @ v - grad_T + gradV - np.asarray(f_ext, float)
    return F, M, gradV


def energia_cinetica(p, v, par, pd):
    return 0.5 * v @ matriz_massa(p, par, pd) @ v


def mola_gas(F1, progressao=1.35, curso=0.15, atrito=60.0):
    """Mola a gás (tipo empurrar) sobre o atuador Z, com dados típicos de catálogo.

    F1: força com a haste estendida (N); progressao = F2/F1 com a haste comprimida;
    atrito: força de atrito FR entre as curvas de compressão e extensão (N).
    A plataforma em z = 0 comprime a mola (força F2) e em z = curso a estende (F1).
    Devolve p, sinal -> força para cima (N), com sinal = -1, 0, +1 somando
    sinal * FR/2 (envoltória do atrito).
    """
    return lambda p, sinal=0: (F1 * (1.0 + (progressao - 1.0) * (1.0 - p[2] / curso))
                               + sinal * atrito / 2.0)


def gravidade_media_z(par, pd):
    """Média de dV/dz na grade do volume de usinagem (carga estática do atuador Z)."""
    xs, ys, zs = np.linspace(0, .3, 7), np.linspace(0, .3, 7), np.linspace(0, .15, 5)
    vals = []
    for x in xs:
        for y in ys:
            for z in zs:
                p = np.array([x, y, z])
                if cinematica_inversa(p, par)[4]:
                    vals.append(_grad(lambda q: energia_potencial(q, par, pd), p)[2])
    return float(np.mean(vals)), float(np.min(vals)), float(np.max(vals))


def dimensionar(par, pd, a_max=5.0, v_av=5.0 / 60.0, mola=None):
    """Pior caso (sem corte) por atuador em grade de pontos do volume de usinagem.

    mola: função p -> força (N) para cima sobre o atuador Z (mola a gás), ou None.
    """
    xs, ys, zs = np.linspace(0, .3, 7), np.linspace(0, .3, 7), np.linspace(0, .15, 5)
    pior_in, pior_g, pior_tot = np.zeros(3), np.zeros(3), np.zeros(3)
    for x in xs:
        for y in ys:
            for z in zs:
                p = np.array([x, y, z])
                if not cinematica_inversa(p, par)[4]:
                    continue
                for sf in ((-1, +1) if mola else (0,)):
                    fm = np.array([0.0, 0.0, mola(p, sf) if mola else 0.0])
                    for k in range(3):
                        for sgn in (+1, -1):
                            e = np.zeros(3); e[k] = sgn
                            F, M, gV = forca_atuadores(p, v_av * e, a_max * e, fm, par, pd)
                            pior_tot = np.maximum(pior_tot, np.abs(F))
                            pior_g = np.maximum(pior_g, np.abs(gV - fm))
                            pior_in = np.maximum(pior_in, np.abs(F - gV + fm))
    return pior_in, pior_g, pior_tot


if __name__ == "__main__":
    from espaco_trabalho import sintetizar_parametros
    pg, _, _ = sintetizar_parametros()        # geometria final (mm)
    par = params_em_metros(pg)
    pd = params_din_de_perfis(pg.a, pg.b)
    a_max, v_av, F_c = 5.0, 5.0 / 60.0, 200.0   # m/s2, m/s, N (especificações)

    # --- Teste 1: só a plataforma tem massa -> F = m_p (a - g) - f_ext (eq. din.)
    pd0 = ParamsDin(m_p=pd.m_p, m_s=0.0, m_1=0.0, mu=0.0)
    p0 = np.array([0.15, 0.15, 0.075])
    acc = np.array([2.0, -1.0, 3.0]); fe = np.array([10.0, 20.0, -5.0])
    F, _, _ = forca_atuadores(p0, [0.05, 0.02, -0.03], acc, fe, par, pd0)
    F_ref = pd0.m_p * (acc - np.array([0, 0, -G])) - fe
    print(f"Teste 1 (só plataforma): erro = {np.abs(F - F_ref).max():.2e} N")

    # --- Teste 2: teorema da energia ao longo de uma trajetória
    t = np.linspace(0, 2.0, 4001); dt = t[1] - t[0]
    w = 2 * np.pi * np.array([0.7, 0.9, 1.3])
    cen = np.array([0.15, 0.15, 0.075]); amp = np.array([0.05, 0.05, 0.03])
    P = cen + amp * np.sin(np.outer(t, w))
    Vv = amp * w * np.cos(np.outer(t, w))
    Aa = -amp * w**2 * np.sin(np.outer(t, w))
    fe = np.array([30.0, -20.0, 40.0])
    Etot = np.array([energia_cinetica(P[k], Vv[k], par, pd)
                     + energia_potencial(P[k], par, pd) for k in range(len(t))])
    dE = np.gradient(Etot, dt)
    pot = np.array([(forca_atuadores(P[k], Vv[k], Aa[k], fe, par, pd)[0] + fe) @ Vv[k]
                    for k in range(len(t))])
    print(f"Teste 2 (balanço de energia): erro máx. de potência = "
          f"{np.abs(dE[5:-5] - pot[5:-5]).max():.2e} W "
          f"(potência máx. = {np.abs(pot).max():.1f} W)")

    # --- Mola a gás no atuador Z: força nominal = média da carga gravitacional
    gm, gmin, gmax = gravidade_media_z(par, pd)
    prog = 1.35                              # F2/F1 típico de catálogo
    F_1 = round(gm / (1.0 + (prog - 1.0) / 2.0) / 10.0) * 10.0
    print(f"\nCarga gravitacional em Z: média {gm:.1f} N (mín. {gmin:.1f}, máx. {gmax:.1f})")
    print(f"Mola a gás: F1 = {F_1:.0f} N, F2 = {F_1 * prog:.0f} N, atrito FR = 60 N")
    mola = mola_gas(F_1, progressao=prog)

    # --- Dimensionamento: pior caso em grade de pontos do volume de usinagem
    for rotulo, m_ in (("sem mola", None), ("com mola", mola)):
        pior_in, pior_g, pior_tot = dimensionar(par, pd, a_max, v_av, mola=m_)
        print(f"\nPior caso por atuador (X, Y, Z), {rotulo}:")
        print("  inercial      :", np.round(pior_in, 1), "N")
        print("  gravidade     :", np.round(pior_g, 1), "N")
        print("  inercial+grav.:", np.round(pior_tot, 1), "N")
        print("  + corte 200 N :", np.round(pior_tot + F_c, 1), "N")

    # --- Fuso de esferas: passo 10 mm, rendimento 0,9, coeficiente 1,5
    pior_in, pior_g, pior_tot = dimensionar(par, pd, a_max, v_av, mola=mola)
    F_tot = pior_tot + F_c
    passo, eta, cs = 0.010, 0.9, 1.5
    T = cs * F_tot * passo / (2 * np.pi * eta)
    n = v_av / passo * 60
    disp = np.array([1.5, 1.5, 4.25])        # N.m disponíveis a 500 rpm: NEMA 23 (X, Y), NEMA 34 (Z)
    print(f"\nTorque no motor (coef. {cs}): {np.round(T, 2)} N.m")
    print(f"Utilização do torque disponível (NEMA 23, NEMA 23, NEMA 34): {np.round(100 * T / disp, 0)} %")
    print(f"Rotação no avanço de trabalho: {n:.0f} rpm")
    print(f"Potência no avanço (F_tot.v)  : {np.round(F_tot * v_av, 1)} W")

    # --- Massa efetiva e inércia refletida no motor (centro do volume)
    Mc = matriz_massa(np.array([0.15, 0.15, 0.075]), par, pd)
    m_ef = np.diag(Mc)
    J_ref = m_ef * (passo / (2 * np.pi))**2          # kg.m2 refletida no eixo do motor
    print(f"\nMassa efetiva (diag. de M, centro): {np.round(m_ef, 2)} kg")
    print(f"Inércia refletida no motor        : {np.round(J_ref * 1e4, 3)} kg.cm2")
