#include <stdio.h>
#include <math.h>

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

    //continuar aqui...

    return 0;
}
