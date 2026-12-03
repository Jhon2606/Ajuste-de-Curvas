#include <stdio.h>
#include <math.h>
#include <float.h>

//somatorios necessarios para as equacoes
typedef struct {
    int n;
    double St;   //soma de t
    double Stt;  //soma de t^2
    double Sy;   //soma de y=ln(N)
    double Sty;  //soma de t*y
} Somatorios;

Somatorios calcular_somatorios(double t[], double y[], int n) {
    Somatorios s = {n, 0, 0, 0, 0};
    int i;
    for (i = 0; i < n; i++) {
        s.St  += t[i];
        s.Stt += t[i] * t[i];
        s.Sy  += y[i];
        s.Sty += t[i] * y[i];
    }
    return s;
}

// Eliminacao e retro-substituicao do T1, adaptadas a duas incognitas.
// A matriz aumentada tem duas colunas de coeficientes e uma de termos independentes.
static int resolver_gauss_2x2(double m[2][3], double x[2]) {
    double tolerancia[2];
    for (int k = 0; k < 2; k++) {
        double escala = fmax(fabs(m[0][k]), fabs(m[1][k]));
        tolerancia[k] = 8.0 * DBL_EPSILON * escala;
    }

    // Pivoteamento parcial: usa o maior modulo na primeira coluna.
    if (fabs(m[1][0]) > fabs(m[0][0])) {
        for (int j = 0; j < 3; j++) {
            double temp = m[0][j];
            m[0][j] = m[1][j];
            m[1][j] = temp;
        }
    }
    if (!isfinite(m[0][0]) || fabs(m[0][0]) <= tolerancia[0]) {
        return 0;
    }

    double fator = m[1][0] / m[0][0];
    for (int j = 1; j < 3; j++) {
        m[1][j] -= fator * m[0][j];
    }
    m[1][0] = 0.0;

    if (!isfinite(m[1][1]) || fabs(m[1][1]) <= tolerancia[1]) {
        return 0;
    }

    x[1] = m[1][2] / m[1][1];
    x[0] = (m[0][2] - m[0][1] * x[1]) / m[0][0];
    return isfinite(x[0]) && isfinite(x[1]);
}

typedef struct {
    double a0;
    double beta0;
    double beta1;
} Ajuste;

static int calcular_ajuste(Somatorios s, Ajuste *ajuste) {
    // Equacoes normais de y = a0 + beta1*t, com y = ln(N).
    double m[2][3] = {
        {s.n, s.St,  s.Sy},
        {s.St, s.Stt, s.Sty}
    };
    double x[2];
    if (!resolver_gauss_2x2(m, x)) {
        return 0;
    }

    double beta0 = exp(x[0]);
    if (!isfinite(beta0) || beta0 <= 0.0) {
        return 0;
    }
    *ajuste = (Ajuste){x[0], beta0, x[1]};
    return 1;
}

int main(int argc, char *argv[]) {
    double t[100], N[100], y[100];
    int n = 0;
    FILE *arq;

    if (argc < 2) {
        printf("Uso: %s arquivo.txt\n", argv[0]);
        return 1;
    }

    arq = fopen(argv[1], "r");
    if (arq == NULL) {
        printf("Nao consegui abrir %s\n", argv[1]);
        return 1;
    }

    while (n < 100 && fscanf(arq, "%lf %lf", &t[n], &N[n]) == 2) {
        if (!isfinite(t[n]) || !isfinite(N[n]) || N[n] <= 0.0) {
            fprintf(stderr, "Ponto %d invalido: t precisa ser finito e N precisa ser finito e positivo.\n", n + 1);
            fclose(arq);
            return 1;
        }
        y[n] = log(N[n]);//linearizacao:y=ln(N)
        n++;
    }
    fclose(arq);

    if (n < 2) {
        printf("Pontos insuficientes para o ajuste\n");
        return 1;
    }

    printf("%d pontos lidos\n", n);

    Somatorios s = calcular_somatorios(t, y, n);

    printf("n   = %d\n", s.n);
    printf("St  = %f\n", s.St);
    printf("Stt = %f\n", s.Stt);
    printf("Sy  = %f\n", s.Sy);
    printf("Sty = %f\n", s.Sty);

    Ajuste ajuste;
    if (!calcular_ajuste(s, &ajuste)) {
        fprintf(stderr, "Nao foi possivel calcular coeficientes validos para o ajuste.\n");
        return 1;
    }

    printf("a0    = %.12g\n", ajuste.a0);
    printf("beta0 = %.12g\n", ajuste.beta0);
    printf("beta1 = %.12g\n", ajuste.beta1);

    return 0;
}
