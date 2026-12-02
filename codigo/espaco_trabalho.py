"""
Levantamento do espaço de trabalho da fresadora 3-P_PaPa (PMR 5245).

Usa o modelo cinemático (modelo_cinematico.py, na mesma pasta). Um ponto p da
ponta da ferramenta pertence ao espaço de trabalho quando:
  1. os cursos dos atuadores são respeitados (s_i dentro de s_lim);
  2. cada braço passivo alcança o ponto: |a-b| <= rho_i <= a+b;
  3. as cadeias passivas ficam afastadas das singularidades:
     |sin(gamma_i)| >= sin(GAMMA_MIN);
  4. não há interferência entre os braços de cadeias diferentes: a distância
     entre os eixos dos braços (segmentos) é maior que a folga FOLGA, que
     representa a seção dos perfis.

Dimensões em mm.
"""
import numpy as np
from modelo_cinematico import Params, E, plano, cinematica_inversa

GAMMA_MIN = np.deg2rad(20.0)     # afastamento mínimo das singularidades
FOLGA = 80.0                     # mm, distância mínima entre eixos de braços
TOLERANCIA_GEOMETRICA = 1e-9    # mm, para comparações de interseção

def parametros_projeto() -> Params:
    """Dimensões obtidas na síntese paramétrica (mm).

    Busca aleatória com refino local, maximizando a cobertura da caixa de
    300 x 300 x 150 mm com braços limitados a 360 mm e bases a 300 mm do volume.
    c[i]: posição lateral do trilho i; d[i]: fixação da cadeia i na plataforma,
    relativa à ponta da ferramenta. Os cursos incluem o deslocamento d[i][i].
    """
    par = Params()
    par.a, par.b = 300.0, 350.0
    par.c = np.array([[0.0, -170.0, -50.0],
                      [-50.0, 0.0, -290.0],
                      [35.0, -130.0, 0.0]])
    par.d = np.array([[-35.0, -80.0, 50.0],
                      [-65.0, 120.0, 130.0],
                      [95.0, 15.0, 170.0]])
    par.s_lim = np.array([[par.d[0][0], 300 + par.d[0][0]],
                          [par.d[1][1], 300 + par.d[1][1]],
                          [par.d[2][2], 150 + par.d[2][2]]])
    return par


def pontos_cadeia(p, par: Params):
    """Base B, ponta do 1º braço L1 e fixação na plataforma P de cada cadeia."""
    s, phi, psi, gam, ok = cinematica_inversa(p, par)
    B, L1, P = [], [], []
    for i in range(3):
        u, v = plano(i)
        b_i = par.c[i] + s[i] * E[i]
        l_i = b_i + par.a * (np.cos(phi[i]) * E[u] + np.sin(phi[i]) * E[v])
        B.append(b_i); L1.append(l_i); P.append(np.asarray(p, float) + par.d[i])
    return np.array(B), np.array(L1), np.array(P), (s, phi, psi, gam, ok)


def dist_segmentos(p1, q1, p2, q2):
    """Distância mínima entre os segmentos p1-q1 e p2-q2 (3D)."""
    d1, d2, r = q1 - p1, q2 - p2, p1 - p2
    a, e, f = d1 @ d1, d2 @ d2, d2 @ r
    if a < 1e-12 and e < 1e-12:
        return np.linalg.norm(r)
    if a < 1e-12:
        s_, t = 0.0, np.clip(f / e, 0, 1)
    else:
        c = d1 @ r
        if e < 1e-12:
            s_, t = np.clip(-c / a, 0, 1), 0.0
        else:
            b = d1 @ d2
            den = a * e - b * b
            s_ = np.clip((b * f - c * e) / den, 0, 1) if den > 1e-12 else 0.0
            t = (b * s_ + f) / e
            if t < 0:
                t, s_ = 0.0, np.clip(-c / a, 0, 1)
            elif t > 1:
                t, s_ = 1.0, np.clip((b - c) / a, 0, 1)
    return np.linalg.norm((p1 + d1 * s_) - (p2 + d2 * t))


def _segmento_intersecta_caixa(a, b, caixa):
    """Testa a interseção de um segmento com uma caixa alinhada aos eixos."""
    t_min, t_max = 0.0, 1.0
    for eixo, (lim_inf, lim_sup) in enumerate(caixa):
        delta = b[eixo] - a[eixo]
        if abs(delta) < 1e-12:
            dentro = (
                lim_inf - TOLERANCIA_GEOMETRICA
                <= a[eixo]
                <= lim_sup + TOLERANCIA_GEOMETRICA
            )
            if not dentro:
                return False
            continue
        t0 = (lim_inf - a[eixo]) / delta
        t1 = (lim_sup - a[eixo]) / delta
        t_min = max(t_min, min(t0, t1))
        t_max = min(t_max, max(t0, t1))
        if t_min > t_max + 1e-12:
            return False
    return True


def _segmentos_paralelogramos(p, par: Params, largura):
    """Gera eixos das barras e travessas da representação dos paralelogramos."""
    bases, meios, fixacoes, (_, phi, psi, _, ok) = pontos_cadeia(p, par)
    if not ok:
        raise ValueError("p deve estar dentro do alcance e dos cursos dos atuadores")
    segmentos = []
    for i in range(3):
        u, v = plano(i)
        for inicio, fim, angulo in (
            (bases[i], meios[i], phi[i]),
            (meios[i], fixacoes[i], psi[i]),
        ):
            normal = -np.sin(angulo) * E[u] + np.cos(angulo) * E[v]
            deslocamento = largura / 2 * normal
            inicio_pos, inicio_neg = inicio + deslocamento, inicio - deslocamento
            fim_pos, fim_neg = fim + deslocamento, fim - deslocamento
            segmentos.extend((
                (i, inicio_pos, fim_pos),
                (i, inicio_neg, fim_neg),
                (i, inicio_pos, inicio_neg),
                (i, fim_pos, fim_neg),
            ))
    return segmentos


def diagnosticar_interferencias(
    p, par: Params, caixa_peca, largura=100.0, raio_perfil=0.0,
    raio_guia=0.0, offset_guia3=30.0,
):
    """Verifica barras contra peça e braços 1/2 contra os eixos da guia 3.

    A caixa da peça usa ((xmin, xmax), (ymin, ymax), (zmin, zmax)).
    Os raios expandem conservadoramente os eixos dos perfis e guias; zero
    verifica somente interseções das linhas centrais. Retorna colisão com a
    peça, colisão potencial com a guia 3 e a menor distância à guia (mm).
    """
    caixa_valida = len(caixa_peca) == 3 and all(
        len(limites) == 2 for limites in caixa_peca
    )
    if not caixa_valida:
        raise ValueError("caixa_peca deve conter os limites x, y e z")
    if any(lim_inf > lim_sup for lim_inf, lim_sup in caixa_peca):
        raise ValueError(
            "os limites inferiores da caixa devem ser menores ou iguais aos superiores"
        )
    if largura <= 0 or raio_perfil < 0 or raio_guia < 0 or offset_guia3 < 0:
        raise ValueError(
            "largura deve ser positiva e raios/offsets não negativos"
        )

    caixa_expandida = tuple(
        (lim_inf - raio_perfil, lim_sup + raio_perfil)
        for lim_inf, lim_sup in caixa_peca
    )
    segmentos = _segmentos_paralelogramos(p, par, largura)
    colisao_peca = any(
        _segmento_intersecta_caixa(inicio, fim, caixa_expandida)
        for _, inicio, fim in segmentos
    )

    guia3 = []
    for offset in (-offset_guia3, offset_guia3):
        deslocamento = offset * E[0]
        guia3.append((
            par.c[2] + par.s_lim[2, 0] * E[2] + deslocamento,
            par.c[2] + par.s_lim[2, 1] * E[2] + deslocamento,
        ))
    distancias = (
        dist_segmentos(inicio, fim, guia_inicio, guia_fim)
        for cadeia, inicio, fim in segmentos
        if cadeia in (0, 1)
        for guia_inicio, guia_fim in guia3
    )
    distancia_guia3 = min(distancias)
    folga_total = raio_perfil + raio_guia + TOLERANCIA_GEOMETRICA
    colisao_guia3 = distancia_guia3 <= folga_total
    return colisao_peca, colisao_guia3, distancia_guia3


def avaliar(p, par: Params):
    """Devolve (viável, motivo) para o ponto p; motivo = '' se viável."""
    B, L1, P, (s, phi, psi, gam, ok) = pontos_cadeia(p, par)
    for i in range(3):
        if not (par.s_lim[i, 0] <= s[i] <= par.s_lim[i, 1]):
            return False, "curso"
    q = np.array([p + par.d[i] - par.c[i] for i in range(3)])
    for i in range(3):
        u, v = plano(i)
        rho = np.hypot(q[i][u], q[i][v])
        if rho < abs(par.a - par.b) or rho > par.a + par.b:
            return False, "alcance"
    if np.min(np.abs(np.sin(gam))) < np.sin(GAMMA_MIN):
        return False, "singularidade"
    for i in range(3):
        for j in range(i + 1, 3):
            for (a1, a2) in ((B[i], L1[i]), (L1[i], P[i])):
                for (b1, b2) in ((B[j], L1[j]), (L1[j], P[j])):
                    if dist_segmentos(a1, a2, b1, b2) < FOLGA:
                        return False, "interferência"
    return True, ""


def levantar(par: Params, passo=10.0, folga_regiao=0.0):
    """Percorre uma grade e devolve os eixos, a máscara e a contagem de motivos."""
    lim = par.s_lim - np.array([[par.d[i][i]] for i in range(3)]) - folga_regiao * np.array([[1, -1]] * 3)
    xs = np.arange(lim[0, 0], lim[0, 1] + 1e-9, passo)
    ys = np.arange(lim[1, 0], lim[1, 1] + 1e-9, passo)
    zs = np.arange(lim[2, 0], lim[2, 1] + 1e-9, passo)
    mask = np.zeros((len(xs), len(ys), len(zs)), bool)
    motivos = {}
    for ix, x in enumerate(xs):
        for iy, y in enumerate(ys):
            for iz, z in enumerate(zs):
                ok, m = avaliar(np.array([x, y, z]), par)
                mask[ix, iy, iz] = ok
                if not ok:
                    motivos[m] = motivos.get(m, 0) + 1
    return xs, ys, zs, mask, motivos


def cobertura(xs, ys, zs, mask, caixa=((0, 300), (0, 300), (0, 150))):
    """Fração da caixa de usinagem coberta pelo espaço de trabalho."""
    ix = (xs >= caixa[0][0]) & (xs <= caixa[0][1])
    iy = (ys >= caixa[1][0]) & (ys <= caixa[1][1])
    iz = (zs >= caixa[2][0]) & (zs <= caixa[2][1])
    sub = mask[np.ix_(ix, iy, iz)]
    return sub.mean(), sub.size


if __name__ == "__main__":
    par = parametros_projeto()
    xs, ys, zs, mask, motivos = levantar(par, passo=10.0)
    frac, n = cobertura(xs, ys, zs, mask)
    print(f"pontos avaliados: {mask.size}; viáveis: {mask.sum()}")
    print(f"cobertura da caixa 300 x 300 x 150 mm: {100 * frac:.1f} % de {n} pontos")
    print("motivos de exclusão:", motivos)
