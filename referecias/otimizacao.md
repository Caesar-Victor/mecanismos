# Aula _Otimizacao
 
 
---
 
## Página 1
 
Otimização
Prof. Tarcisio Coelho
2013
 
---
 
## Página 2
 
Tópicos
• Introdução
• Método do Gradiente Reduzido Generalizado
• Exemplo
• Aplicações
 
---
 
## Página 3
 
Introdução
OTIMIZAÇÃO
Definição matemática
Classificação dos 
problemas e/ou métodos 
de Otimização
Significado para 
Sistemas Mecânicos
 
---
 
## Página 4
 
Significado para sistemas mecânicos
• Otimização refere-se a maximização ou 
minimização de uma função
• Esta função representa, por exemplo, um 
critério de projeto ou de operação de um 
determinado equipamento
• Exemplos: 
a) minimizar a potência consumida pelos atuadores 
de um manipulador robótico durante um ciclo 
de movimentação
b) Minimizar a massa de uma viga sujeita a 
carregamento
 
---
 
## Página 5
 
Significado para sistemas mecânicos
• Otimização refere-se a maximização ou 
minimização de uma função
• Esta função representa, por exemplo, um 
critério de projeto ou de operação de um 
determinado equipamento
• Exemplos: 
a) minimizar a potência consumida pelos atuadores 
de um manipulador robótico durante um ciclo 
de movimentação
b) Minimizar a massa de uma viga sujeita a 
carregamento
 
---
 
## Página 6
 
Significado para sistemas mecânicos
• Otimização refere-se a maximização ou 
minimização de uma função
• Esta função representa, por exemplo, um 
critério de projeto ou de operação de um 
determinado equipamento
• Exemplos: 
a) Maximizar o espaço de trabalho de um 
manipulador robótico
b) Minimizar a massa de uma viga sujeita a 
carregamento
 
---
 
## Página 7
 
Classificação dos problemas e/ou 
métodos de Otimização
a) quanto à existência ou não de restrições
b) Quanto ao tipo de função-objetivo: 
programação linear ou não-linear
c) Quanto ao emprego de cálculo de derivadas 
(ex. de busca “dicotomia”)
 
---
 
## Página 8
 
Classificação dos problemas e/ou 
métodos de Otimização
a) quanto à existência ou não de restrições
b) Quanto ao tipo de função-objetivo: 
programação linear ou não-linear
c) Quanto ao emprego de cálculo de derivadas 
(ex. de busca “dicotomia”)
 
---
 
## Página 9
 
Classificação dos problemas e/ou 
métodos de Otimização
a) quanto à existência ou não de restrições
b) Quanto ao tipo de função-objetivo: 
programação linear ou não-linear
c) Quanto ao emprego de cálculo de derivadas 
(ex. de busca “dicotomia”)
 
---
 
## Página 10
 
Definição matemática
𝒙= [𝑥1, 𝑥2, … , 𝑥𝑁]𝑇 
 
𝑓(𝒙) 
 
𝒈 𝒙 𝐽𝑥1 ≥𝟎 
 
𝒉 𝒙 𝐾𝑥1 = 𝟎 
Minimizar    f(x)
 
---
 
## Página 11
 
Método do Gradiente Reduzido 
Generalizado  (Gabrielle; Ragsdell, 1977,1989)
• Aplicável a:
– funções-objetivo não-lineares
– Restrições lineares e/ou não-lineares
• Baseia-se:
– No cálculo de derivadas de 1ª. ordem
 
---
 
## Página 12
 
Método do Gradiente Reduzido 
Generalizado  (Gabrielle; Ragsdell, 1977,1989)
• Minimizar    f(x)
𝒙= [𝑥1, 𝑥2, … , 𝑥𝑁]𝑇 
𝑓(𝒙) 
𝒉 𝒙 𝑀𝑥1 = 𝟎 
𝑑𝑓=  𝜕𝑓
𝜕𝑥1
…
𝜕𝑓
𝜕𝑥𝑁
 
1𝑥𝑁
 
𝑑𝑥1
⋮
𝑑𝑥𝑁
 
𝑁𝑥1
 
M=J+K
 
---
 
## Página 13
 
Método do Gradiente Reduzido 
Generalizado
• Minimizar    f(x)
𝒙= [𝑥1, 𝑥2, … , 𝑥𝑁]𝑇 
𝑓(𝒙) 
𝒉 𝒙 𝑀𝑥1 = 𝟎 
𝑑𝑓=  𝜕𝑓
𝜕𝑥1
…
𝜕𝑓
𝜕𝑥𝑁
 
1𝑥𝑁
 
𝑑𝑥1
⋮
𝑑𝑥𝑁
 
𝑁𝑥1
 
M=J+K
 
---
 
## Página 14
 
Método do Gradiente Reduzido 
Generalizado
𝑑𝑓=  
𝜕𝑓
𝜕𝑥1
…
𝜕𝑓
𝜕𝑥𝑄
   
𝜕𝑓
𝜕𝑥𝑄+1
…
𝜕𝑓
𝜕𝑥𝑁
 
1𝑥𝑁
 
 
 
 
 
 𝑑𝑥1
⋮
𝑑𝑥𝑄
𝑑𝑥𝑄+1
⋮
𝑑𝑥𝑁 
 
 
 
 
 
𝑁𝑥1
 
𝑑𝑓=  𝛁zf T
𝛁yf T 1𝑥𝑁 𝑑𝒛
𝑑𝒚 
𝑁𝑥1
 
𝑑𝑓= 𝛁zf T𝑑𝒛 + 𝛁yf T𝑑𝒚 
𝒙= [𝒛, 𝒚]𝑇
 
---
 
## Página 15
 
Método do Gradiente Reduzido 
Generalizado
𝑑𝑓=  
𝜕𝑓
𝜕𝑥1
…
𝜕𝑓
𝜕𝑥𝑄
   
𝜕𝑓
𝜕𝑥𝑄+1
…
𝜕𝑓
𝜕𝑥𝑁
 
1𝑥𝑁
 
 
 
 
 
 𝑑𝑥1
⋮
𝑑𝑥𝑄
𝑑𝑥𝑄+1
⋮
𝑑𝑥𝑁 
 
 
 
 
 
𝑁𝑥1
 
𝑑𝑓=  𝛁zf T
𝛁yf T 1𝑥𝑁 𝑑𝒛
𝑑𝒚 
𝑁𝑥1
 
𝑑𝑓= 𝛁zf T𝑑𝒛 + 𝛁yf T𝑑𝒚 
𝒙= [𝒛, 𝒚]𝑇 
N-Mx1        Mx1
 
---
 
## Página 16
 
Método do Gradiente Reduzido 
Generalizado
𝑑𝑓=  
𝜕𝑓
𝜕𝑥1
…
𝜕𝑓
𝜕𝑥𝑄
   
𝜕𝑓
𝜕𝑥𝑄+1
…
𝜕𝑓
𝜕𝑥𝑁
 
1𝑥𝑁
 
 
 
 
 
 𝑑𝑥1
⋮
𝑑𝑥𝑄
𝑑𝑥𝑄+1
⋮
𝑑𝑥𝑁 
 
 
 
 
 
𝑁𝑥1
 
𝑑𝑓=  𝛁zf T
𝛁yf T 1𝑥𝑁 𝑑𝒛
𝑑𝒚 
𝑁𝑥1
 
𝑑𝑓= 𝛁zf T𝑑𝒛 + 𝛁yf T𝑑𝒚 
𝒙= [𝒛, 𝒚]𝑇
 
---
 
## Página 17
 
Método do Gradiente Reduzido 
Generalizado
𝑑𝑓=  
𝜕𝑓
𝜕𝑥1
…
𝜕𝑓
𝜕𝑥𝑄
   
𝜕𝑓
𝜕𝑥𝑄+1
…
𝜕𝑓
𝜕𝑥𝑁
 
1𝑥𝑁
 
 
 
 
 
 𝑑𝑥1
⋮
𝑑𝑥𝑄
𝑑𝑥𝑄+1
⋮
𝑑𝑥𝑁 
 
 
 
 
 
𝑁𝑥1
 
𝑑𝑓=  𝛁zf T
𝛁yf T 1𝑥𝑁 𝑑𝒛
𝑑𝒚 
𝑁𝑥1
 
𝑑𝑓= 𝛁zf T𝑑𝒛 + 𝛁yf T𝑑𝒚 
𝒙= [𝒛, 𝒚]𝑇
 
---
 
## Página 18
 
Método do Gradiente Reduzido 
Generalizado
𝑑𝑓=  
𝜕𝑓
𝜕𝑥1
…
𝜕𝑓
𝜕𝑥𝑄
   
𝜕𝑓
𝜕𝑥𝑄+1
…
𝜕𝑓
𝜕𝑥𝑁
 
1𝑥𝑁
 
 
 
 
 
 𝑑𝑥1
⋮
𝑑𝑥𝑄
𝑑𝑥𝑄+1
⋮
𝑑𝑥𝑁 
 
 
 
 
 
𝑁𝑥1
 
𝑑𝑓=  𝛁zf T
𝛁yf T 1𝑥𝑁 𝑑𝒛
𝑑𝒚 
𝑁𝑥1
 
𝑑𝑓= 𝛁zf T𝑑𝒛 + 𝛁yf T𝑑𝒚 
𝒙= [𝒛, 𝒚]𝑇
 
---
 
## Página 19
 
Método do Gradiente Reduzido 
Generalizado
𝑑𝒉𝑀𝑥1 =  
𝑑ℎ1
⋮
𝑑ℎ𝑀
 =
 
 
 
 
 𝜕ℎ1
𝜕𝑥1
⋯
𝜕ℎ1
𝜕𝑥𝑁
⋮
⋱
⋮
𝜕ℎ𝑀
𝜕𝑥1
⋯
𝜕ℎ𝑀
𝜕𝑥𝑁 
 
 
 
 
 
𝑑𝑥1
⋮
𝑑𝑥𝑁
 =  
0
⋮
0
 
𝑀𝑥1
 
𝑑𝒉𝑀𝑥1 =  𝐶𝑀𝑥𝑄
𝐽𝑀𝑥𝑀  𝑑𝒛𝑄𝑥1
𝑑𝒚𝑀𝑥1
 =  
0
⋮
0
 
𝑀𝑥1
 
𝐶𝑑𝒛+ 𝐽𝑑𝒚= 𝟎 
𝐽𝑑𝒚= −𝐶𝑑𝒛 
𝑑𝒚= −𝐽−1𝐶𝑑𝒛
 
---
 
## Página 20
 
Método do Gradiente Reduzido 
Generalizado
𝑑𝑓=  𝛁zfT −𝛁yf T J−1 C 𝑑𝒛 
𝛁rf  
𝑑𝑓= 𝛁zf T𝑑𝒛 + 𝛁yf T𝑑𝒚 
𝑑𝑓=  𝛁zf T −𝛁yf T J−1 C 𝑑𝒛 
Gradiente reduzido generalizado
 
---
 
## Página 21
 
Exemplo
• Minimizar a função f(x) = f(x1,x2) = x1
2  +  x2
2
sujeita à restrição de igualdade
h(x) = h(x1,x2) = 2x1 +  x2 – 1 = 0
 
---
 
## Página 22
 
Exemplo
• N=2         M=J+K=0+1=1            Q=N-M=2-1=1
• z=x1
y=x2
𝑑𝑓= 𝜕𝑓
𝜕𝑥1
𝑑𝑥1 + 𝜕𝑓
𝜕𝑥2
𝑑𝑥2 = 2𝑥1 𝑑𝑥1 + 2𝑥2 𝑑𝑥2 
𝑑ℎ= 𝜕ℎ
𝜕𝑥1
𝑑𝑥1 + 𝜕ℎ
𝜕𝑥2
𝑑𝑥2 = 0
 
---
 
## Página 23
 
Exemplo
• N=2         M=J+K=0+1=1            Q=N-M=2-1=1
• z=x1
y=x2
𝑑𝑓= 𝜕𝑓
𝜕𝑥1
𝑑𝑥1 + 𝜕𝑓
𝜕𝑥2
𝑑𝑥2 = 2𝑥1 𝑑𝑥1 + 2𝑥2 𝑑𝑥2 
𝑑ℎ= 𝜕ℎ
𝜕𝑥1
𝑑𝑥1 + 𝜕ℎ
𝜕𝑥2
𝑑𝑥2 = 0
 
---
 
## Página 24
 
Exemplo
• N=2         M=J+K=0+1=1            Q=N-M=2-1=1
• z=x1
y=x2
𝑑𝑓= 𝜕𝑓
𝜕𝑥1
𝑑𝑥1 + 𝜕𝑓
𝜕𝑥2
𝑑𝑥2 = 2𝑥1 𝑑𝑥1 + 2𝑥2 𝑑𝑥2 
𝑑ℎ= 𝜕ℎ
𝜕𝑥1
𝑑𝑥1 + 𝜕ℎ
𝜕𝑥2
𝑑𝑥2 = 0
 
---
 
## Página 25
 
Exemplo
• N=2         M=J+K=0+1=1            Q=N-M=2-1=1
• z=x1
y=x2
𝑑𝑓= 𝜕𝑓
𝜕𝑥1
𝑑𝑥1 + 𝜕𝑓
𝜕𝑥2
𝑑𝑥2 = 2𝑥1 𝑑𝑥1 + 2𝑥2 𝑑𝑥2 
𝑑ℎ= 𝜕ℎ
𝜕𝑥1
𝑑𝑥1 + 𝜕ℎ
𝜕𝑥2
𝑑𝑥2 = 0
 
---
 
## Página 26
 
Exemplo
𝑑𝑓= 𝜕𝑓
𝜕𝑥1
𝑑𝑥1 + 𝜕𝑓
𝜕𝑥2
𝑑𝑥2 = 2𝑥1 𝑑𝑥1 + 2𝑥2 𝑑𝑥2 
𝑑ℎ= 𝜕ℎ
𝜕𝑥1
𝑑𝑥1 + 𝜕ℎ
𝜕𝑥2
𝑑𝑥2 = 0 
𝑑ℎ= 2 𝑑𝑥1 + 𝑑𝑥2 = 0 
𝑑𝑥2 = −2 𝑑𝑥1 
𝑑𝑓= 2𝑥1 𝑑𝑥1 + 2𝑥2  −2 𝑑𝑥1 = (2𝑥1 −4𝑥2 )𝑑𝑥1 
Gradiente reduzido generalizado
 
---
 
## Página 27
 
Exemplo
k
x1
x2
f
h
r f
Δx1
Δx2
λ
0
1
-1
2
0
6
-0,6
1,2
0,1
1
0,4
0,2
0,2
0
0
0
0
0,1
Obs:   Resolução pelo Método analítico
𝑓 𝑥1, 𝑥2 = 𝑥1
2  + 𝑥2
2 
𝑓 𝑥1, 𝑥2 = 𝑥1
2  + (1 −2𝑥1)2 = 5 𝑥1
2 −4𝑥1 + 1
 
---
 
## Página 28
 
Exemplo
k
x1
x2
f
h
r f
Δx1
Δx2
λ
0
1
-1
2
0
6
-0,6
1,2
0,1
1
0,4
0,2
0,2
0
0
0
0
0,1
Obs:   Resolução pelo Método analítico
𝑓 𝑥1, 𝑥2 = 𝑥1
2  + 𝑥2
2 
𝑓 𝑥1, 𝑥2 = 𝑥1
2  + (1 −2𝑥1)2 = 5 𝑥1
2 −4𝑥1 + 1
 
---
 
## Página 29
 
Exemplo
k
x1
x2
f
h
r f
Δx1
Δx2
λ
0
1
-1
2
0
6
-0,6
1,2
0,1
1
0,4
0,2
0,2
0
0
0
0
0,1
Obs:   Resolução pelo Método analítico
𝑓 𝑥1, 𝑥2 = 𝑥1
2  + 𝑥2
2 
𝑓 𝑥1, 𝑥2 = 𝑥1
2  + (1 −2𝑥1)2 = 5 𝑥1
2 −4𝑥1 + 1
 
---
 
## Página 30
 
Exemplo
k
x1
x2
f
h
r f
Δx1
Δx2
λ
0
1
-1
2
0
6
-0,6
1,2
0,1
1
0,4
0,2
0,2
0
0
0
0
0,1
Obs:   Resolução pelo Método analítico
 
---
 
## Página 31
 
Exemplo
Obs:   Resolução pelo Método analítico
𝑓 𝑥1, 𝑥2 = 𝑥1
2  + 𝑥2
2
 
---
 
## Página 32
 
Exemplo
Obs:   Resolução pelo Método analítico
𝑓 𝑥1, 𝑥2 = 𝑥1
2  + 𝑥2
2 
𝑓 𝑥1, 𝑥2 = 𝑥1
2  + (1 −2𝑥1)2 = 5 𝑥1
2 −4𝑥1 + 1
 
---
 
## Página 33
 
Exemplo
Obs:   Resolução pelo Método analítico
𝑓 𝑥1, 𝑥2 = 𝑥1
2  + 𝑥2
2 
𝑓 𝑥1, 𝑥2 = 𝑥1
2  + (1 −2𝑥1)2 = 5 𝑥1
2 −4𝑥1 + 1 
𝑑𝑓
𝑑𝑥1
= 10 𝑥1 − 4 = 0 
𝑥1 = 0,4 
𝑑2𝑓
𝑑𝑥1
2 = 10 > 0
 
---
 
## Página 34
 
Aplicações
• Atividade: Leitura e apresentação dos artigos
• Artigo 1
• Artigo 2
• Artigo 3
