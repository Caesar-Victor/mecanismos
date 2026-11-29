"""
Modelo cinemático da fresadora 3-P_PaPa (PMR 5245).

Arquitetura: três cadeias ativas iguais. A cadeia i tem um atuador linear
(cursor) na direção e_i (X, Y, Z) e, em série, dois paralelogramos (Pa) cujos
eixos de rotação são paralelos a e_i. Os paralelogramos mantêm a orientação da
plataforma, que só se translada.

Convenções (ver relatório):
  p        posição da plataforma (ponta da ferramenta), em mm
  s[i]     coordenada do atuador i, em mm
  c[i]     posição lateral do trilho i (c[i] . e_i = 0)
  d[i]     vetor da ponta da ferramenta ao ponto de fixação da cadeia i
  a, b     comprimentos dos dois braços (manivelas dos paralelogramos)
  (u_i, v_i) = (e_{i+1}, e_{i+2}): eixos do plano perpendicular a e_i
  phi, psi ângulos absolutos dos dois braços no plano (u_i, v_i)
  gamma    ângulo relativo entre os braços, gamma = psi - phi

Os valores de PARAMS são iniciais e servem para validar o modelo; serão
substituídos pelos valores obtidos na síntese paramétrica (otimização).
"""
from dataclasses import dataclass, field
import numpy as np

E = np.eye(3)  # e_1 = X, e_2 = Y, e_3 = Z


@dataclass
class Params:
    a: float = 300.0
    b: float = 300.0
    # posição lateral dos trilhos (mm); c[i] . e_i = 0
    c: np.ndarray = field(default_factory=lambda: np.array([
        [0.0, -150.0, 75.0],     # cadeia 1 (atuador em X, plano YZ)
        [-150.0, 0.0, 75.0],     # cadeia 2 (atuador em Y, plano ZX)
        [-150.0, 150.0, 0.0],    # cadeia 3 (atuador em Z, plano XY)
    ]))
    # ponto de fixação de cada cadeia na plataforma, relativo à ponta (mm)
    d: np.ndarray = field(default_factory=lambda: np.zeros((3, 3)))
    # cursos dos atuadores (mm): [mínimo, máximo]
    s_lim: np.ndarray = field(default_factory=lambda: np.array([
        [0.0, 300.0], [0.0, 300.0], [0.0, 150.0]]))
    # configuração do cotovelo de cada cadeia (+1 ou -1)
    sigma: np.ndarray = field(default_factory=lambda: np.array([1, 1, 1]))


def plano(i):
    """Índices (u, v) dos eixos do plano perpendicular a e_i (ordem cíclica)."""
    return (i + 1) % 3, (i + 2) % 3


def cinematica_inversa(p, par: Params):
    """Dado p, devolve s (3,), phi (3,), psi (3,), gamma (3,) e viabilidade."""
    p = np.asarray(p, float)
    s = np.zeros(3)
    phi = np.zeros(3)
    psi = np.zeros(3)
    gam = np.zeros(3)
    ok = True
    for i in range(3):
        u, v = plano(i)
        q = p + par.d[i] - par.c[i]          # fixação da cadeia - base do braço
        s[i] = q[i]                          # componente ao longo de e_i
        r = np.array([q[u], q[v]])           # componentes no plano
        rho = np.hypot(*r)
        cg = (rho**2 - par.a**2 - par.b**2) / (2 * par.a * par.b)
        if abs(cg) > 1.0:                    # fora de |a-b| <= rho <= a+b
            ok = False
            cg = np.clip(cg, -1.0, 1.0)
        g = par.sigma[i] * np.arccos(cg)
        f = np.arctan2(r[1], r[0]) - np.arctan2(par.b * np.sin(g),
                                                par.a + par.b * np.cos(g))
        phi[i], psi[i], gam[i] = f, f + g, g
        if not (par.s_lim[i, 0] <= s[i] <= par.s_lim[i, 1]):
            ok = False
    return s, phi, psi, gam, ok


def cinematica_direta(s, par: Params):
    """Dado s, devolve p. A solução é única: p_i = s_i - d_i . e_i + c_i . e_i."""
    s = np.asarray(s, float)
    p = np.zeros(3)
    for i in range(3):
        p[i] = s[i] - par.d[i][i]
    return p


def residuo_fechamento(p, s, phi, psi, par: Params):
    """Resíduo das equações de fechamento de cada cadeia (deve ser ~ 0)."""
    res = []
    for i in range(3):
        u, v = plano(i)
        base = par.c[i] + s[i] * E[i]
        pos = base + par.a * (np.cos(phi[i]) * E[u] + np.sin(phi[i]) * E[v]) \
                   + par.b * (np.cos(psi[i]) * E[u] + np.sin(psi[i]) * E[v])
        res.append(pos - (np.asarray(p) + par.d[i]))
    return np.array(res)


def jacobiano_numerico(p, par: Params, h=1e-4):
    """J = ds/dp por diferenças finitas centrais."""
    J = np.zeros((3, 3))
    for k in range(3):
        dp = np.zeros(3)
        dp[k] = h
        s1 = cinematica_inversa(np.asarray(p) + dp, par)[0]
        s0 = cinematica_inversa(np.asarray(p) - dp, par)[0]
        J[:, k] = (s1 - s0) / (2 * h)
    return J


def indice_singularidade_passiva(gamma):
    """|sin(gamma_i)|: 1 = braços a 90 graus; 0 = braço estendido ou dobrado."""
    return np.abs(np.sin(gamma))


if __name__ == "__main__":
    par = Params()
    rng = np.random.default_rng(0)

    # 1) pontos dentro do volume de usinagem 300 x 300 x 150 mm
    n = 2000
    pts = rng.uniform([0, 0, 0], [300, 300, 150], size=(n, 3))
    viaveis = 0
    erro_fk = 0.0
    erro_fech = 0.0
    erro_J = 0.0
    gmin = np.inf
    for p in pts:
        s, phi, psi, gam, ok = cinematica_inversa(p, par)
        if not ok:
            continue
        viaveis += 1
        erro_fk = max(erro_fk, np.linalg.norm(cinematica_direta(s, par) - p))
        erro_fech = max(erro_fech,
                        np.abs(residuo_fechamento(p, s, phi, psi, par)).max())
        erro_J = max(erro_J, np.abs(jacobiano_numerico(p, par) - np.eye(3)).max())
        gmin = min(gmin, indice_singularidade_passiva(gam).min())

    print(f"pontos viáveis no volume de usinagem: {viaveis}/{n}")
    print(f"erro máximo da cinemática direta     : {erro_fk:.2e} mm")
    print(f"erro máximo das equações de fechamento: {erro_fech:.2e} mm")
    print(f"desvio máximo de J em relação a I     : {erro_J:.2e}")
    print(f"menor |sin(gamma)| nas cadeias passivas: {gmin:.3f}")