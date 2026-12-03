"""
Etapa única de síntese paramétrica (busca aleatória + refino local).
Grava geometria_final.json, lido por todos os outros scripts.
Rodar de novo só se mudar a busca, as especificações ou o espaço de projeto.
"""
import numpy as np
import espaco_trabalho as et

if __name__ == "__main__":
    par, pontos_ref, pontos_sint = et.sintetizar_parametros()   # seed=0, 32 iterações
    xs, ys, zs, mask, motivos = et.levantar(par, passo=10.0)
    frac, n = et.cobertura(xs, ys, zs, mask)
    info = dict(seed=0, iteracoes=32, passo_busca=30.0, passo_validacao=10.0,
                pontos_ref=int(pontos_ref), pontos_sint=int(pontos_sint),
                pontos_total=int(n), cobertura=float(frac))
    et.salvar_geometria(par, info)
    print(f"viáveis: referência {pontos_ref}/{n} -> sintetizada {pontos_sint}/{n} "
          f"({100 * frac:.2f} %)")
    print(f"a = {par.a:.1f} mm, b = {par.b:.1f} mm")
    print("trilhos c (mm):\n", np.round(par.c, 2))
    print("fixações d (mm):\n", np.round(par.d, 2))
    print("cursos s_lim (mm):\n", np.round(par.s_lim, 2))
    print("motivos de exclusão:", motivos)
    print(f"geometria salva em {et.ARQUIVO_GEOMETRIA.name}")