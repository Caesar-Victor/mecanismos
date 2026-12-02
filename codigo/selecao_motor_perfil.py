"""
Seleção do perfil das manivelas e dos motores (PMR 5245).

Para cada perfil candidato calcula a massa, a rigidez à flexão EI na direção do
atuador, as forças máximas (com corte de 200 N e mola a gás no eixo Z) e o
torque exigido dos motores (fuso de passo 10 mm, rendimento 0,9, coeficiente de
segurança 1,5). Compara com o torque disponível a 500 rpm: NEMA 23 nos eixos X e
Y e NEMA 34 no eixo Z.

Usa a geometria final de espaco_trabalho.parametros_projeto().

Os torques disponíveis são valores típicos de catálogo (torque de retenção x
fração disponível a 500 rpm) e devem ser confirmados na curva torque x
velocidade do motor e do driver escolhidos.
"""
import numpy as np
import massas
from modelo_cinematico import Params
from espaco_trabalho import parametros_projeto
from modelo_dinamico import (params_em_metros, params_din_de_perfis, dimensionar,
                             gravidade_media_z, mola_gas)

RHO_AL, E_AL = 2700.0, 70e9

# (nome, perfil (largura no plano, altura na direção do atuador, espessura), rho, E)
CANDIDATOS = [
    ("aço 30x30x1,5",  (30.0, 30.0, 1.5),  massas.RHO_ACO, massas.E_ACO),
    ("aço 40x40x2,0",  (40.0, 40.0, 2.0),  massas.RHO_ACO, massas.E_ACO),
    ("aço 30x60x2,0",  (30.0, 60.0, 2.0),  massas.RHO_ACO, massas.E_ACO),
    ("aço 40x80x2,0",  (40.0, 80.0, 2.0),  massas.RHO_ACO, massas.E_ACO),
    ("aço 40x80x3,0",  (40.0, 80.0, 3.0),  massas.RHO_ACO, massas.E_ACO),
    ("aço 50x100x3,0", (50.0, 100.0, 3.0), massas.RHO_ACO, massas.E_ACO),
    ("aço 60x120x3,0", (60.0, 120.0, 3.0), massas.RHO_ACO, massas.E_ACO),
    ("alumínio 40x80x2,0", (40.0, 80.0, 2.0), RHO_AL, E_AL),
]
T_DISP = {"NEMA 23": 3.0 * 0.5, "NEMA 34": 8.5 * 0.5}   # N.m a 500 rpm
F_C, PASSO, ETA, CS = 200.0, 0.010, 0.9, 1.5
LIMITE = 0.70                                            # utilização máxima
PROG = 1.35                                              # F2/F1 da mola a gás

if __name__ == "__main__":
    pg = parametros_projeto()                 # geometria final (mm)
    par = params_em_metros(pg)
    print(f"{'perfil':20s} {'kg/m':>6s} {'EI(N.m2)':>9s} {'m_p':>5s} {'F_mola':>6s} "
          f"{'T_XY':>5s} {'T_Z':>5s} {'N23 XY':>7s} {'N34 Z':>6s}")
    for nome, perfil, rho, E in CANDIDATOS:
        pd = params_din_de_perfis(pg.a, pg.b, perfil=perfil, rho=rho)
        gm = gravidade_media_z(par, pd)[0]
        F1 = round(gm / (1.0 + (PROG - 1.0) / 2.0) / 10.0) * 10.0
        _, _, tot = dimensionar(par, pd, mola=mola_gas(F1, progressao=PROG))
        T = CS * (tot + F_C) * PASSO / (2 * np.pi * ETA)
        EI = E * massas.inercia_metalon(*perfil) * 1e-12
        mu = massas.mu_metalon(*perfil, rho)
        u23 = max(T[0], T[1]) / T_DISP["NEMA 23"]
        u34 = T[2] / T_DISP["NEMA 34"]
        ok = "ok" if max(u23, u34) <= LIMITE else "--"
        print(f"{nome:20s} {mu:6.3f} {EI:9.0f} {pd.m_p:5.2f} {gm:6.1f} "
              f"{max(T[0], T[1]):5.2f} {T[2]:5.2f} {100*u23:6.0f}% {100*u34:5.0f}%  {ok}")
