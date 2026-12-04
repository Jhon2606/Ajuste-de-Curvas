# Ajuste-de-Curvas
Trabalho 2 de Algoritmos Numéricos: ajuste de curvas pelo método dos mínimos quadrados para o modelo N = β0·e^(β1·t), usando dados de carbono-14. A partir dos coeficientes β0 e β1, estima a idade de uma amostra. Implementado sem bibliotecas de regressão.

## Como rodar

```sh
gcc -Wall -o ajuste main.c -lm
./ajuste carbono14.txt
```

Sem o segundo argumento o programa usa o N do enunciado (53307321157). Pra testar outro valor: `./ajuste carbono14.txt 40000000000`.

## Como funciona

Tirando o ln dos dois lados, o modelo vira uma reta: `ln(N) = ln(β0) + β1·t`. Com `y = ln(N)` e `a0 = ln(β0)`, montamos as equações normais com os somatórios de `t`, `t²`, `y` e `t·y` e resolvemos o sistema 2x2 com a eliminação de Gauss do T1. Depois é só fazer `β0 = e^a0` e isolar o t pra achar a idade: `t = (ln(N) - a0)/β1`.

## Resultados

| | |
|---|---|
| β0 | 60261493592.6 |
| β1 | -0.00221165632018 |
| R² (em ln N) | 0.988081 |
| Idade para N = 53307321157 | ~55,44 anos |
