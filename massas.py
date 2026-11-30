"""
Estimativa de massas da fresadora 3-P_PaPa a partir de perfis e chapas de
mercado (PMR 5245).

As peças fabricadas (chapas, metalon, tubos) têm massa calculada por
volume x densidade, com um acréscimo K_ACESS para parafusos, pinos,
rolamentos e soldas. Os componentes comerciais (blocos de guia, castanha do
fuso, conjunto do fuso de usinagem) entram com massas estimadas, a confirmar
em catálogo.

Dimensões em mm, densidades em kg/m3, massas em kg.
"""
import numpy as np

RHO_ACO = 7850.0
E_ACO = 210e9          # Pa
K_ACESS = 1.15         # acréscimo de 15% (parafusos, pinos, rolamentos, soldas)

# --- escolhas de projeto (podem ser alteradas) ---
PERFIL_MANIVELA = (40.0, 80.0, 3.0)   # metalon retangular: largura no plano x altura
                                      # na direção do atuador x espessura
LARGURA_PA = 100.0                    # distância entre as duas manivelas (mm)
CHAPA_CURSOR = (150.0, 100.0, 8.0)    # c x l x e
CHAPA_L1 = (120.0, 100.0, 6.0)
CHAPA_PLATAFORMA = (150.0, 150.0, 8.0)
TUBO_FUSO = (50.0, 3.0, 150.0)        # diâmetro externo, espessura, comprimento
BLOCOS_GUIA = 2 * 0.4                 # kg, estimado (2 blocos por cursor)
CASTANHA = 0.5                        # kg, estimado (castanha + suporte)
CONJUNTO_FUSO = 0.8                   # kg, estimado (rotor, mandril e ferramenta)


def area_metalon(b, h, e):
    return b * h - (b - 2 * e) * (h - 2 * e)                 # mm2


def inercia_metalon(b, h, e):
    return (b * h**3 - (b - 2 * e) * (h - 2 * e)**3) / 12.0  # mm4


def mu_metalon(b, h, e, rho=RHO_ACO):
    return area_metalon(b, h, e) * 1e-6 * rho                # kg/m


def massa_chapa(c, l, e, rho=RHO_ACO):
    return c * l * e * 1e-9 * rho


def massa_tubo(D, e, L, rho=RHO_ACO):
    area = np.pi / 4 * (D**2 - (D - 2 * e)**2)
    return area * L * 1e-9 * rho


def estimar(a_mm=300.0, b_mm=300.0, perfil=None, rho=RHO_ACO):
    """Devolve os parâmetros de massa e o detalhamento por componente.

    perfil = (largura no plano, altura na direção do atuador, espessura), em mm;
    a altura é a dimensão em que o perfil resiste à flexão causada pelas cargas
    na direção do atuador.
    """
    perfil = perfil or PERFIL_MANIVELA
    mu = mu_metalon(*perfil, rho) * K_ACESS
    acopl = mu_metalon(*perfil, rho) * LARGURA_PA * 1e-3 * K_ACESS
    itens = {
        "cursor: chapa": massa_chapa(*CHAPA_CURSOR) * K_ACESS,
        "cursor: blocos de guia": BLOCOS_GUIA,
        "cursor: castanha": CASTANHA,
        "L1: chapa": massa_chapa(*CHAPA_L1) * K_ACESS,
        "plataforma: chapa": massa_chapa(*CHAPA_PLATAFORMA) * K_ACESS,
        "plataforma: 3 acopladores": 3 * acopl,
        "plataforma: alojamento do fuso": massa_tubo(*TUBO_FUSO) * K_ACESS,
        "plataforma: conjunto do fuso": CONJUNTO_FUSO,
    }
    m_s = sum(v for k, v in itens.items() if k.startswith("cursor"))
    m_1 = itens["L1: chapa"]
    m_p = sum(v for k, v in itens.items() if k.startswith("plataforma"))
    return dict(m_p=m_p, m_s=m_s, m_1=m_1, mu=mu, itens=itens)


def comparar_perfis(a_mm=300.0):
    """Massa e rigidez à flexão (E.I) de perfis candidatos de metalon de aço."""
    candidatos = [(20, 20, 1.2), (30, 30, 1.5), (40, 40, 2.0)]
    linhas = []
    for (b, h, e) in candidatos:
        mu = mu_metalon(b, h, e)
        EI = E_ACO * inercia_metalon(b, h, e) * 1e-12      # N.m2
        linhas.append(((b, h, e), mu, mu * a_mm * 1e-3, EI))
    return linhas


if __name__ == "__main__":
    r = estimar()
    print("Massas por componente (kg):")
    for k, v in r["itens"].items():
        print(f"  {k:34s} {v:6.3f}")
    print(f"m_p = {r['m_p']:.3f} kg | m_s = {r['m_s']:.3f} kg | "
          f"m_1 = {r['m_1']:.3f} kg | mu = {r['mu']:.3f} kg/m")
    print("\nPerfis candidatos (metalon de aço):")
    for (perf, mu, mm, EI) in comparar_perfis():
        print(f"  {perf}: mu = {mu:.3f} kg/m, manivela = {mm:.3f} kg, EI = {EI:.0f} N.m2")