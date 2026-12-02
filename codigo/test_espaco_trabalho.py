import math
import unittest

import numpy as np

from espaco_trabalho import (
    _segmento_intersecta_caixa,
    diagnosticar_interferencias,
    cobertura,
    avaliar,
    levantar,
    parametros_projeto,
    sintetizar_parametros,
)


class TestDiagnosticoInterferencias(unittest.TestCase):
    def test_segmento_intersecta_caixa(self):
        caixa = ((-0.5, 0.5), (-0.5, 0.5), (-0.5, 0.5))
        self.assertTrue(_segmento_intersecta_caixa(
            np.array([-1.0, 0.0, 0.0]), np.array([1.0, 0.0, 0.0]), caixa
        ))
        self.assertFalse(_segmento_intersecta_caixa(
            np.array([-1.0, 2.0, 0.0]), np.array([1.0, 2.0, 0.0]), caixa
        ))
        self.assertTrue(_segmento_intersecta_caixa(
            np.array([-1.0, 0.5, 0.0]), np.array([1.0, 0.5, 0.0]), caixa
        ))

    def test_ramo_altera_folga_da_guia_3(self):
        caixa_peca = ((40.0, 220.0), (80.0, 200.0), (100.0, 150.0))
        raio_perfil = math.hypot(40.0, 80.0) / 2
        p = np.array([60.0, 100.0, 150.0])
        resultados = {}
        for sigma1 in (1, -1):
            par = parametros_projeto()
            par.sigma = np.array([sigma1, 1, 1])
            resultados[sigma1] = diagnosticar_interferencias(
                p, par, caixa_peca, raio_perfil=raio_perfil
            )

        self.assertFalse(resultados[1][1])
        self.assertTrue(resultados[-1][1])
        self.assertLess(resultados[-1][2], raio_perfil)

    def test_rejeita_caixa_com_limites_invertidos(self):
        par = parametros_projeto()
        with self.assertRaises(ValueError):
            diagnosticar_interferencias(
                np.array([150.0, 150.0, 75.0]),
                par,
                ((1.0, 0.0), (0.0, 1.0), (0.0, 1.0)),
            )

    def test_ramos_sigma1_tem_espacos_distintos(self):
        coberturas = {}
        for sigma1 in (1, -1):
            par = parametros_projeto()
            par.sigma = np.array([sigma1, 1, 1])
            xs, ys, zs, mask, _ = levantar(par, passo=10.0)
            coberturas[sigma1], _ = cobertura(xs, ys, zs, mask)

        self.assertGreater(coberturas[1], 0.99)
        self.assertLess(coberturas[-1], 0.40)

    def test_grade_vetorizada_corresponde_a_avaliacao_ponto_a_ponto(self):
        par = parametros_projeto()
        xs, ys, zs, mask, _ = levantar(par, passo=30.0)
        for ix, x in enumerate(xs):
            for iy, y in enumerate(ys):
                for iz, z in enumerate(zs):
                    self.assertEqual(mask[ix, iy, iz], avaliar(np.array([x, y, z]), par)[0])

    def test_sintese_local_nao_reduz_cobertura(self):
        _, cobertura_inicial, cobertura_final = sintetizar_parametros(
            seed=1, iteracoes=2, passo_busca=60.0, passo_validacao=60.0
        )
        self.assertGreaterEqual(cobertura_final, cobertura_inicial)


if __name__ == "__main__":
    unittest.main()
