"""
Compara a cobertura do espaço de trabalho entre ramos de montagem (sigma),
com a geometria final fixa (geometria_final.json).
"""
import math
import numpy as np
import espaco_trabalho as et

RAMOS = [(1, 1, 1), (-1, 1, 1), (-1, 1, -1)]   # (sigma1, sigma2, sigma3); edite à vontade
CAIXA_PECA = ((40.0, 220.0), (80.0, 200.0), (100.0, 150.0))   # bloco ilustrativo
RAIO_PERFIL = math.hypot(40.0, 80.0) / 2                       # 44,7 mm
PASSO = 10.0


def analisar(sigma):
    par = et.carregar_geometria(sigma=sigma)
    xs, ys, zs, mask, motivos = et.levantar(par, passo=PASSO)
    frac, n = et.cobertura(xs, ys, zs, mask)
    n_viaveis = int(mask.sum())

    col_peca = col_guia = livres = 0
    for ix, x in enumerate(xs):
        for iy, y in enumerate(ys):
            for iz, z in enumerate(zs):
                if not mask[ix, iy, iz]:
                    continue
                c_peca, c_guia, _ = et.diagnosticar_interferencias(
                    np.array([x, y, z]), par, CAIXA_PECA, raio_perfil=RAIO_PERFIL)
                col_peca += c_peca
                col_guia += c_guia
                livres += (not c_peca) and (not c_guia)
    return dict(sigma=sigma, total=int(mask.size), viaveis=n_viaveis, cobertura=frac,
                motivos=motivos, col_peca=col_peca, col_guia=col_guia, livres=livres)


if __name__ == "__main__":
    resultados = []
    for sigma in RAMOS:
        print(f"analisando sigma = {sigma} ...", flush=True)
        resultados.append(analisar(sigma))

    print(f"\n{'ramo':>14s} {'viáveis':>8s} {'cobertura':>10s} {'peça':>7s} {'guia 3':>7s} {'livres':>7s}")
    for r in resultados:
        print(f"{str(r['sigma']):>14s} {r['viaveis']:8d} {100 * r['cobertura']:9.2f}% "
              f"{r['col_peca']:7d} {r['col_guia']:7d} {r['livres']:7d}")
    print()
    for r in resultados:
        print(f"{r['sigma']}: motivos de exclusão {r['motivos']}; "
              f"livres = {100 * r['livres'] / r['total']:.2f}% da grade ({r['total']} pontos)")