// Declarando as bibliotecas necessárias para a execução do fluxo de potência
#include <stdio.h>
#include <math.h>
#include <complex.h>
#include <time.h>

// Declarando como constantes os tipos de barras possíveis para diferenciação
// Barra Slack: 1; Barra de Geração: 2; Barra de Carga: 3
#define SLACK 1
#define PV 2
#define PQ 3
// Declarando tolerância adotada para o método
#define Erro 1e-8
// Declarando número de barras utilizado no sistema estudado
#define NUM_BARRAS 9
// Declarando número de linhas presentes no sistema
#define NUM_LINHAS 9

// Criando uma struct para armazenar os dados das barras relacionados às tensões e potências 
typedef struct{
    int tipo;
    double complex V;
    double V_controlada;
    double P_liq;
    double Q_liq;
    double Q_min, Q_max;
} Dados; 

// Criando uma outra struct para armazenar os dados de admitância e susceptância, além de origem e fim das linhas de transmissão que conectam as barras
typedef struct{
    int orig;
    int dest;
    double complex Ys;
    double complex Bs;
} Linha;

// Criando um vetor de 9 posições, referentes às barras do sistema
Dados Barra[NUM_BARRAS];

// Criando um vetor de 9 posições, referentes às linhas de transmissão
Linha Y[NUM_LINHAS]; 

// Criando uma matriz 9x9 para armazenar os dados de admitância do sistema de potência estudado
double complex Ybus[NUM_BARRAS][NUM_BARRAS];

// Função para preencher os dados iniciais na matriz de impedâncias, na struct das barras e na struct de linhas 
void setup_sep(){
    // Preenchendo as structs referentes a cada barra com os dados fornecidos pelo IEEE - 9 barras
    // Barra 1 - Slack
    Barra[0].tipo = SLACK;
    Barra[0].V = 1.04 + 0.0*I;
    Barra[0].V_controlada = 1.04;
    Barra[0].P_liq = 72.3/100.0;
    Barra[0].Q_liq = 27.03/100.0;
    Barra[0].Q_min = 0.0;
    Barra[0].Q_max = 0.0;

    // Barra 2 - PV
    Barra[1].tipo = PV;
    Barra[1].V = 1.0 + 0.0*I;
    Barra[1].V_controlada = 1.025;
    Barra[1].P_liq = 163.0/100.0;
    Barra[1].Q_liq = 6.54/100.0;
    Barra[1].Q_min = -300.0/100.0;
    Barra[1].Q_max = 300.0/100.0;

    // Barra 3 - PV
    Barra[2].tipo = PV;
    Barra[2].V = 1.0 + 0.0*I;
    Barra[2].V_controlada = 1.025;
    Barra[2].P_liq = 85.0/100.0;
    Barra[2].Q_liq = -10.95/100.0;
    Barra[2].Q_min = -300.0/100.0;
    Barra[2].Q_max = 300.0/100.0;

    // Barra 4 - PQ
    Barra[3].tipo = PQ;
    Barra[3].V = 1.0 + 0.0*I;
    Barra[3].V_controlada = 1.0;
    Barra[3].P_liq = 0.0;
    Barra[3].Q_liq = 0.0;
    Barra[3].Q_min = 0.0;
    Barra[3].Q_max = 0.0;

    // Barra 5 - PQ
    Barra[4].tipo = PQ;
    Barra[4].V = 1.0 + 0.0*I;
    Barra[4].V_controlada = 1.0;
    Barra[4].P_liq = -90.0/100.0;
    Barra[4].Q_liq = -30.0/100.0;
    Barra[4].Q_min = 0.0;
    Barra[4].Q_max = 0.0;

    // Barra 6 - PQ
    Barra[5].tipo = PQ;
    Barra[5].V = 1.0 + 0.0*I;
    Barra[5].V_controlada = 1.0;
    Barra[5].P_liq = 0.0;
    Barra[5].Q_liq = 0.0;
    Barra[5].Q_min = 0.0;
    Barra[5].Q_max = 0.0;

    // Barra 7 - PQ
    Barra[6].tipo = PQ;
    Barra[6].V = 1.0 + 0.0*I;
    Barra[6].V_controlada = 1.0;
    Barra[6].P_liq = -100.0/100.0;
    Barra[6].Q_liq = -35.0/100.0;
    Barra[6].Q_min = 0.0;
    Barra[6].Q_max = 0.0;

    // Barra 8 - PQ
    Barra[7].tipo = PQ;
    Barra[7].V = 1.0 + 0.0*I;
    Barra[7].V_controlada = 1.0;
    Barra[7].P_liq = 0.0;
    Barra[7].Q_liq = 0.0;
    Barra[7].Q_min = 0.0;
    Barra[7].Q_max = 0.0;

    // Barra 9 - PQ
    Barra[8].tipo = PQ;
    Barra[8].V = 1.0 + 0.0*I;
    Barra[8].V_controlada = 1.0;
    Barra[8].P_liq = -125.0/100.0;
    Barra[8].Q_liq = -50.0/100.0;
    Barra[8].Q_min = 0.0;
    Barra[8].Q_max = 0.0;

    // Preenchendo agora os dados específicos de cada linha de conexão entre as barras
    // Conexão Barras 1-4
    Y[0].orig = 1;
    Y[0].dest = 4;
    Y[0].Ys = 1/(0.0576*I);
    Y[0].Bs = 0.0;

    // Conexão Barras 4-5
    Y[1].orig = 4;
    Y[1].dest = 5;
    Y[1].Ys = 1/(0.017 + 0.092*I);
    Y[1].Bs = (0.158*I)/2.0;

    // Conexão Barras 5-6
    Y[2].orig = 5;
    Y[2].dest = 6;
    Y[2].Ys = 1/(0.039 + 0.17*I);
    Y[2].Bs = (0.358*I)/2.0;

    // Conexão Barras 3-6
    Y[3].orig = 3;
    Y[3].dest = 6;
    Y[3].Ys = 1/(0.0586*I);
    Y[3].Bs = 0.0;

    // Conexão Barras 6-7
    Y[4].orig = 6;
    Y[4].dest = 7;
    Y[4].Ys = 1/(0.0119 + 0.1008*I);
    Y[4].Bs = (0.209*I)/2.0;

    // Conexão Barras 7-8
    Y[5].orig = 7;
    Y[5].dest = 8;
    Y[5].Ys = 1/(0.0085 + 0.072*I);
    Y[5].Bs = (0.149*I)/2.0;

    // Conexão Barras 8-2
    Y[6].orig = 8;
    Y[6].dest = 2;
    Y[6].Ys = 1/(0.0625*I);
    Y[6].Bs = 0.0;

    // Conexão Barras 8-9
    Y[7].orig = 8;
    Y[7].dest = 9;
    Y[7].Ys = 1/(0.032 + 0.161*I);
    Y[7].Bs = (0.306*I)/2.0;

    // Conexão Barras 9-4
    Y[8].orig = 9;
    Y[8].dest = 4;
    Y[8].Ys = 1/(0.01 + 0.085*I);
    Y[8].Bs = (0.176*I)/2.0;

    // Preenchendo a matriz admitância com os dados da struct de linhas
    Ybus[0][0]=Y[0].Ys;     Ybus[0][1]=0.0;         Ybus[0][2]=0.0;         Ybus[0][3]=-(Y[0].Ys);                              Ybus[0][4]=0.0;                             Ybus[0][5]=0.0;                                     Ybus[0][6]=0.0;                             Ybus[0][7]=0.0;                                     Ybus[0][8]=0.0;
    Ybus[1][0]=0.0;         Ybus[1][1]=Y[6].Ys;     Ybus[1][2]=0.0;         Ybus[1][3]=0.0;                                     Ybus[1][4]=0.0;                             Ybus[1][5]=0.0;                                     Ybus[1][6]=0.0;                             Ybus[1][7]=-(Y[6].Ys);                              Ybus[1][8]=0.0; 
    Ybus[2][0]=0.0;         Ybus[2][1]=0.0;         Ybus[2][2]=Y[3].Ys;     Ybus[2][3]=0.0;                                     Ybus[2][4]=0.0;                             Ybus[2][5]=-(Y[3].Ys);                              Ybus[2][6]=0.0;                             Ybus[2][7]=0.0;                                     Ybus[2][8]=0.0;
    Ybus[3][0]=-(Y[0].Ys);  Ybus[3][1]=0.0;         Ybus[3][2]=0.0;         Ybus[3][3]=Y[0].Ys+Y[1].Ys+Y[8].Ys+Y[1].Bs+Y[8].Bs; Ybus[3][4]=-(Y[1].Ys);                      Ybus[3][5]=0.0;                                     Ybus[3][6]=0.0;                             Ybus[3][7]=0.0;                                     Ybus[3][8]=-(Y[8].Ys); 
    Ybus[4][0]=0.0;         Ybus[4][1]=0.0;         Ybus[4][2]=0.0;         Ybus[4][3]=-(Y[1].Ys);                              Ybus[4][4]=Y[1].Ys+Y[2].Ys+Y[1].Bs+Y[2].Bs; Ybus[4][5]=-(Y[2].Ys);                              Ybus[4][6]=0.0;                             Ybus[4][7]=0.0;                                     Ybus[4][8]=0.0; 
    Ybus[5][0]=0.0;         Ybus[5][1]=0.0;         Ybus[5][2]=-(Y[3].Ys);  Ybus[5][3]=0.0;                                     Ybus[5][4]=-(Y[2].Ys);                      Ybus[5][5]=Y[3].Ys+Y[2].Ys+Y[4].Ys+Y[2].Bs+Y[4].Bs; Ybus[5][6]=-(Y[4].Ys);                      Ybus[5][7]=0.0;                                     Ybus[5][8]=0.0;
    Ybus[6][0]=0.0;         Ybus[6][1]=0.0;         Ybus[6][2]=0.0;         Ybus[6][3]=0.0;                                     Ybus[6][4]=0.0;                             Ybus[6][5]=-(Y[4].Ys);                              Ybus[6][6]=Y[4].Ys+Y[5].Ys+Y[4].Bs+Y[5].Bs; Ybus[6][7]=-(Y[5].Ys);                              Ybus[6][8]=0.0; 
    Ybus[7][0]=0.0;         Ybus[7][1]=-(Y[6].Ys);  Ybus[7][2]=0.0;         Ybus[7][3]=0.0;                                     Ybus[7][4]=0.0;                             Ybus[7][5]=0.0;                                     Ybus[7][6]=-(Y[5].Ys);                      Ybus[7][7]=Y[6].Ys+Y[5].Ys+Y[7].Ys+Y[5].Bs+Y[7].Bs; Ybus[7][8]=-(Y[7].Ys); 
    Ybus[8][0]=0.0;         Ybus[8][1]=0.0;         Ybus[8][2]=0.0;         Ybus[8][3]=-(Y[8].Ys);                              Ybus[8][4]=0.0;                             Ybus[8][5]=0.0;                                     Ybus[8][6]=0.0;                             Ybus[8][7]=-(Y[7].Ys);                              Ybus[8][8]=Y[7].Ys+Y[8].Ys+Y[7].Bs+Y[8].Bs;
}

 
// Iniciando função principal do código
int main (){

    // Criando marcadores para realizar a medição do tempo de execução do código
    clock_t tempo_i, tempo_f;
    double tempo_tot;
    
    // Chamando a função que configura o sistema de barras e linhas de transmissão
    setup_sep();

    // Declarando variáveis que auxiliarão na execução do código e na aplicação de Gauss-Seidel 
    int cont = 0;
    double precisao = 1.0;
    double complex espelho[NUM_BARRAS];
    double complex somatorio_c = 0.0+0.0*I;
    double complex somatorio_q = 0.0+0.0*I;

    printf("\n\nIniciando metodo de Gauss-Seidel para resolucao de sistema de potencia IEEE 9 barras\n\n\n");
    // Marcação inicial de tempo 
    tempo_i = clock();
    
    // Iniciando o laço de repetição do método
    while(precisao > Erro && cont < 1000){

        // Preenchendo um vetor com os valores de tensões das barras antes da iteração, para posterior cálculo de precisão
        for(int e=0; e<NUM_BARRAS; e++){
            espelho[e] = Barra[e].V;
        }

        // Percorrendo as barras do sistemas para realizar o cálculo das tensões 
        for(int i=0; i<NUM_BARRAS; i++){
            // Se a barra em questão for a Slack, ela é ignorada
            if (Barra[i].tipo == SLACK)
            continue;

            // Se a barra for do tipo PV, primeiro é realizado o cálculo dos reativos (Q) da barra, para em seguida se calcular a tensão
            else if(Barra[i].tipo == PV){
                // Cálculo dos reativos 
                somatorio_q = 0.0+0.0*I;
                for(int k=0; k<NUM_BARRAS; k++){
                    somatorio_q = somatorio_q + Ybus[i][k]*Barra[k].V;
                }
                Barra[i].Q_liq = -cimag(conj(Barra[i].V)*somatorio_q);

                // Se a potência reativa da barra estiver acima do limite máximo, ela é declarada como igual ao valor máximo de Q
                // Nesse caso, a PV se torna uma PQ durante ao menos 1 iteração
                if(Barra[i].Q_liq >= Barra[i].Q_max){
                    Barra[i].Q_liq = Barra[i].Q_max;
                    somatorio_c = 0.0+0.0*I;
                    for(int k=0; k<NUM_BARRAS; k++){
                        if(k!=i){
                            somatorio_c = somatorio_c + Ybus[i][k]*Barra[k].V;
                        }
                    }
                    // Cálculo da tensão considerando a potência reativa em limite máximo
                    Barra[i].V = (1.0/Ybus[i][i])*(((Barra[i].P_liq - Barra[i].Q_liq*I)/conj(Barra[i].V))-somatorio_c);
                }

                // Se a potência reativa da barra estiver abaixo do limite mínimo, ela é declarada como igual ao valor mínimo de Q
                // Nesse caso, a PV também se torna uma PQ durante pelo menos 1 iteração
                else if(Barra[i].Q_liq <= Barra[i].Q_min){
                    Barra[i].Q_liq = Barra[i].Q_min;
                    somatorio_c = 0.0+0.0*I;
                    for(int k=0; k<NUM_BARRAS; k++){
                        if(k!=i){
                            somatorio_c = somatorio_c + Ybus[i][k]*Barra[k].V;
                        }
                    }
                    // Cálculo da tensão considerando a potência reativa em limite mínimo
                    Barra[i].V = (1.0/Ybus[i][i])*(((Barra[i].P_liq - Barra[i].Q_liq*I)/conj(Barra[i].V))-somatorio_c);
                }

                // Se os reativos estiverem dentro dos limites, realiza-se o cálculo do ângulo da tensão fornecida, mantendo o módulo do gerador
                else if(Barra[i].Q_liq > Barra[i].Q_min && Barra[i].Q_liq < Barra[i].Q_max){
                    somatorio_c = 0.0+0.0*I;
                    for(int k=0; k<NUM_BARRAS; k++){
                        if(k!=i){
                            somatorio_c = somatorio_c + Ybus[i][k]*Barra[k].V;
                        }
                    }
                    // Cálculo da tensão e aplicação do módulo da tensão fornecida pelo gerador
                    double complex V_calc = (1.0/Ybus[i][i])*(((Barra[i].P_liq - Barra[i].Q_liq*I)/conj(Barra[i].V))-somatorio_c);
                    Barra[i].V = Barra[i].V_controlada*(V_calc/cabs(V_calc));
                }
            }

            // Se a barra for PQ, aplica-se o método de Gauss-Seidel diretamente, realizando o somatório das correntes conforme a fórmula
            else if(Barra[i].tipo == PQ){
                somatorio_c = 0.0+0.0*I;
                for(int k=0; k<NUM_BARRAS; k++){
                    if(k!=i){
                    somatorio_c = somatorio_c + Ybus[i][k]*Barra[k].V;
                    }
                }
                // Cálculo da tensão em cada barra PQ
                Barra[i].V = (1.0/Ybus[i][i])*(((Barra[i].P_liq - Barra[i].Q_liq*I)/conj(Barra[i].V))-somatorio_c);
            }

            

        }
        // Realiza-se o cálculo da diferença entre os valores atuais das tensões nas barras e os valores prévios à aplicação do método para se verificar a precisão obtida
        double dif_max = 0.0;
        double diferenca[NUM_BARRAS];
        for(int m=0; m<NUM_BARRAS; m++){
            if(Barra[m].tipo != SLACK){
                diferenca[m] = cabs(Barra[m].V - espelho[m]);
                // Adota-se o valor da maior diferença entre uma tensão atual e uma tensão anterior como a precisão obtida até o momento 
                if(diferenca[m] > dif_max){
                    dif_max = diferenca[m];
                }
            }
            
        }

        precisao = dif_max;
        cont++;
        double complex p_linha_tot = 0.0 + 0.0*I;
        // Se a precisão desejada for alcançada, o cálculo para 
        if(precisao <= Erro){

            // Marcação final do tempo de execução
            tempo_f = clock();
            // Cálculo do tempo total consumido
            tempo_tot = ((double)(tempo_f - tempo_i)/CLOCKS_PER_SEC) * 1000.0;

            // Calculando valor final da potência fornecida pela barra Slack para o sistema
            double complex somatorio_S = 0.0 + 0.0*I;
            // Loop que soma a contribuição de cada termo da matriz admitância para a potência gerada na Slack
            for (int i=0; i<NUM_BARRAS; i++){
                somatorio_S = somatorio_S + Barra[i].V * Ybus[0][i];
            }
            double complex S_slack = Barra[0].V * conj(somatorio_S);

            Barra[0].P_liq = creal(S_slack);
            Barra[0].Q_liq = cimag(S_slack);

            // Impressão dos resultados obtidos em relação ao número de iterações, tempo consumido e variáveis do sistema determinadas
            printf("O metodo de Gauss-Seidel convergiu usando um total de %d iteracoes, alcancando precisao de %.12lf.\n", cont, precisao);
            printf("O tempo necessario para a execucao foi de %lf milissegundos.\n", tempo_tot);
            printf("Exibindo resultados finais de dados associados ao fluxo de potencia: \n\n");
            printf("======================================================================================================================\n");
            printf("                                      Tensoes, angulos e potencia gerada/consumida                                    \n");
            printf("======================================================================================================================\n");
            printf("Barra                Mod(pu)                   Arg(graus)                  Pb(MW)                      Qb(MVAr)       \n\n");
            for(int r=0; r<NUM_BARRAS; r++){
                printf("%d                    %8.6lf                  %9.6lf                %11.6lf                  %10.6lf\n", r+1, cabs(Barra[r].V), carg(Barra[r].V)*180/M_PI, Barra[r].P_liq*100.0, Barra[r].Q_liq*100.0);
            }
            printf("\n\n\n\n\n");
            printf("=====================================================================================================================================\n");
            printf("                                             Potencia injetada, potencia recebida e perdas                                           \n");
            printf("=====================================================================================================================================\n");
            printf("Inicio    Fim              Injecao(MVA)                  Recebimento(MVA)              P. totais(MVA)        P. transmissao(MVA)     \n\n");
            for(int f=0; f<NUM_LINHAS; f++){
                int inicio = Y[f].orig - 1;
                int fim = Y[f].dest - 1;

                double complex I_inicio = (Barra[inicio].V - Barra[fim].V)*Y[f].Ys + Barra[inicio].V*Y[f].Bs; 
                double complex S_inicio = Barra[inicio].V * conj(I_inicio)*100.0;
                double complex I_fim = (Barra[fim].V - Barra[inicio].V)*Y[f].Ys + Barra[fim].V*Y[f].Bs; 
                double complex S_fim = Barra[fim].V * conj(I_fim)*100.0;
                double complex I_tms = (Barra[inicio].V - Barra[fim].V)*Y[f].Ys;
                double complex perda = (Barra[inicio].V - Barra[fim].V)*conj(I_tms)*100.0;
                p_linha_tot = p_linha_tot + perda;

                printf("%d         %d         %10.4lf+j(%8.4lf)          %10.4lf+j(%8.4lf)      %10.4lf+j(%8.4lf)    %10.4lf+j(%8.4lf)\n", inicio+1, fim+1, creal(S_inicio), cimag(S_inicio), creal(S_fim), cimag(S_fim), creal(S_inicio)+creal(S_fim), cimag(S_inicio)+cimag(S_fim), creal(perda), cimag(perda));
            }
            // Imprimindo perdas totais devido às impedâncias das linhas 
            printf("\nSomatorio de perdas das linhas: %.6lf + j(%.6lf)\n", creal(p_linha_tot), cimag(p_linha_tot));
            // Adicionando um break apenas por redundância (para destacar que o loop se encerra aqui, se convergir) e por boa prática
            break;
        }

        // Se o sistema não convergir em 1000 iterações, o método é encerrado e a não convergência até aquele ponto é declarada
        if(cont == 1000){
            printf("O metodo de Gauss-Seidel nao convergiu para a configuracao atual em 1000 iteracoes");
        }

    }
    printf("\n\n");

    return 0;
}