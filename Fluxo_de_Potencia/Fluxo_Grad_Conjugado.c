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
// Declarando o número de resíduos presentes nas barras (1 resíduo P para cada barra PV e 2 resíduos P e Q para cada barra PQ: 2*1 + 6*2 = 14)
#define NUM_RESIDS 14

// Criando uma struct para armazenar os dados das barras relacionados às tensões e potências 
typedef struct{
    int tipo;
    double complex V;
    double Mod_V;
    double Arg_V;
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

// Criando as submatrizes de derivadas de tamanho 9x9
double H[NUM_BARRAS][NUM_BARRAS];
double N[NUM_BARRAS][NUM_BARRAS];
double M[NUM_BARRAS][NUM_BARRAS];
double L[NUM_BARRAS][NUM_BARRAS];

// Criando um vetor para armazenar os resíduos de potência de dimensão 14 e a Jacobiana de dimensão 14x14
double resids[NUM_RESIDS];
double J[NUM_RESIDS][NUM_RESIDS];

// Criando os vetores para armazenar os dados do gradiente (taxa de variação de cada resíduo) e da direção determinada com base nesse gradiente
double gradiente[NUM_RESIDS];
double grad_ant[NUM_RESIDS];
double direcao[NUM_RESIDS];
double beta = 0.0;
double alpha;
double escalar_atual, escalar_ant;

// Criando uma matriz 9x9 para armazenar os dados de admitância do sistema de potência estudado
double complex Ybus[NUM_BARRAS][NUM_BARRAS];

// Declarando variáveis que auxiliarão na execução do código e na aplicação de Newton-Raphson 
int cont = 0;
double precisao = 1.0;
double G, B, theta;
double P_resid[NUM_BARRAS];
double Q_resid[NUM_BARRAS];
double P_calc[NUM_BARRAS];
double Q_calc[NUM_BARRAS];
int posicao=0, col_J=0, lin_J=0;
double somatorio_p = 0.0;
double somatorio_q = 0.0;
double dif_max = 0.0;

// Função para preencher os dados iniciais na matriz de impedâncias, na struct das barras e na struct de linhas 
void setup_sep(){
    // Preenchendo as structs referentes a cada barra com os dados fornecidos pelo IEEE - 9 barras
    // Barra 1 - Slack
    Barra[0].tipo = SLACK;
    Barra[0].V = 1.04 + 0.0*I;
    Barra[0].Mod_V = 1.04;
    Barra[0].Arg_V = 0.0;
    Barra[0].V_controlada = 1.04;
    Barra[0].P_liq = 72.3/100.0;
    Barra[0].Q_liq = 27.03/100.0;
    Barra[0].Q_min = 0.0;
    Barra[0].Q_max = 0.0;

    // Barra 2 - PV
    Barra[1].tipo = PV;
    Barra[1].V = 1.0 + 0.0*I;
    Barra[1].Mod_V = 1.025;
    Barra[1].Arg_V = 0.0;
    Barra[1].V_controlada = 1.025;
    Barra[1].P_liq = 163.0/100.0;
    Barra[1].Q_liq = 6.54/100.0;
    Barra[1].Q_min = -300.0/100.0;
    Barra[1].Q_max = 300.0/100.0;

    // Barra 3 - PV
    Barra[2].tipo = PV;
    Barra[2].V = 1.0 + 0.0*I;
    Barra[2].Mod_V = 1.025;
    Barra[2].Arg_V = 0.0;
    Barra[2].V_controlada = 1.025;
    Barra[2].P_liq = 85.0/100.0;
    Barra[2].Q_liq = -10.95/100.0;
    Barra[2].Q_min = -300.0/100.0;
    Barra[2].Q_max = 300.0/100.0;

    // Barra 4 - PQ
    Barra[3].tipo = PQ;
    Barra[3].V = 1.0 + 0.0*I;
    Barra[3].Mod_V = 1.0;
    Barra[3].Arg_V = 0.0;
    Barra[3].V_controlada = 1.0;
    Barra[3].P_liq = 0.0;
    Barra[3].Q_liq = 0.0;
    Barra[3].Q_min = 0.0;
    Barra[3].Q_max = 0.0;

    // Barra 5 - PQ
    Barra[4].tipo = PQ;
    Barra[4].V = 1.0 + 0.0*I;
    Barra[4].Mod_V = 1.0;
    Barra[4].Arg_V = 0.0;
    Barra[4].V_controlada = 1.0;
    Barra[4].P_liq = -90.0/100.0;
    Barra[4].Q_liq = -30.0/100.0;
    Barra[4].Q_min = 0.0;
    Barra[4].Q_max = 0.0;

    // Barra 6 - PQ
    Barra[5].tipo = PQ;
    Barra[5].V = 1.0 + 0.0*I;
    Barra[5].Mod_V = 1.0;
    Barra[5].Arg_V = 0.0;
    Barra[5].V_controlada = 1.0;
    Barra[5].P_liq = 0.0;
    Barra[5].Q_liq = 0.0;
    Barra[5].Q_min = 0.0;
    Barra[5].Q_max = 0.0;

    // Barra 7 - PQ
    Barra[6].tipo = PQ;
    Barra[6].V = 1.0 + 0.0*I;
    Barra[6].Mod_V = 1.0;
    Barra[6].Arg_V = 0.0;
    Barra[6].V_controlada = 1.0;
    Barra[6].P_liq = -100.0/100.0;
    Barra[6].Q_liq = -35.0/100.0;
    Barra[6].Q_min = 0.0;
    Barra[6].Q_max = 0.0;

    // Barra 8 - PQ
    Barra[7].tipo = PQ;
    Barra[7].V = 1.0 + 0.0*I;
    Barra[7].Mod_V = 1.0;
    Barra[7].Arg_V = 0.0;
    Barra[7].V_controlada = 1.0;
    Barra[7].P_liq = 0.0;
    Barra[7].Q_liq = 0.0;
    Barra[7].Q_min = 0.0;
    Barra[7].Q_max = 0.0;

    // Barra 9 - PQ
    Barra[8].tipo = PQ;
    Barra[8].V = 1.0 + 0.0*I;
    Barra[8].Mod_V = 1.0;
    Barra[8].Arg_V = 0.0;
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

// Função auxiliar para realizar o cálculo dos resíduos de potência do sistema
void calc_resids() {
    // Busca-se o valor dos resíduos de potência para verificar a precisão inicial 
    dif_max = 0.0;
    for(int j=0; j<NUM_BARRAS; j++){
        somatorio_p = 0.0;
        somatorio_q = 0.0;
    
        // A Slack não entra no cálculo dos resíduos
        if(Barra[j].tipo == SLACK){
            continue;
        }

        // Loop que percorre a matriz, somando a contribuição de cada termo para as potências líquidas das barras
        for(int k=0; k<NUM_BARRAS; k++){
            G = creal(Ybus[j][k]);
            B = cimag(Ybus[j][k]);
            theta = Barra[j].Arg_V - Barra[k].Arg_V;                    
            somatorio_p = somatorio_p + Barra[k].Mod_V*(G*cos(theta) + B*sin(theta));
            somatorio_q = somatorio_q + Barra[k].Mod_V*(G*sin(theta) - B*cos(theta));
        }
        // Calculando a potência ativa e reativa de cada barra
        P_calc[j] = Barra[j].Mod_V * somatorio_p;
        Q_calc[j] = Barra[j].Mod_V * somatorio_q;

        // O resíduo de P é dado pela diferença entre o valor de P líquida na struct e o valor calculado acima
        P_resid[j] = Barra[j].P_liq - P_calc[j];
        // A precisão é dada pelo valor do maior resíduo encontrado
        // Se o valor atual for maior que a maior diferença encontrada, a precisão é atualizada
        if(fabs(P_resid[j]) > dif_max){
            dif_max = fabs(P_resid[j]);
        }
        // O mesmo ocorre para a potência reativa, mas apenas para as barras PQ
        if(Barra[j].tipo == PQ){
            Q_resid[j] = Barra[j].Q_liq - Q_calc[j];
            if(fabs(Q_resid[j]) > dif_max){
                dif_max = fabs(Q_resid[j]);
            }
        }
        }
        precisao = dif_max;
        
        // Organizando o vetor de resíduos, colocando em um vetor só as contribuições de P e Q
        posicao = 0;
        // Primeiro se colocam no vetor os resíduos de P
        for(int g=0; g<NUM_BARRAS; g++){
            if(Barra[g].tipo == SLACK){
                continue;
            } 
            resids[posicao] = P_resid[g];
            posicao++;
        }
        // Em seguida, adiciona-se os resíduos de Q (apenas das barras PQ)
        for(int g=0; g<NUM_BARRAS; g++){
            if(Barra[g].tipo == SLACK || Barra[g].tipo == PV){
                continue;
            } 
            resids[posicao] = Q_resid[g];
            posicao++;
        }
}

// Função auxiliar para realizar o cálculo do gradiente, do beta (utilizando a fórmula de Polak-Ribière) e da direção do passo realizado
void calc_grad() {
    double numerador_PR = 0.0;
    escalar_atual = 0.0;
    // Loop para calcular o valor do gradiente usando a Jacobiana e os resíduos atuais, além de calcular os escalares necessários para o cálculo do fator beta
    for (int m=0; m<NUM_RESIDS; m++){
        gradiente[m] = 0.0;
        for(int n=0; n<NUM_RESIDS; n++){
            gradiente[m] = gradiente[m] - J[n][m]*resids[n];
        }
        escalar_atual = escalar_atual + gradiente[m]*gradiente[m];
        numerador_PR = numerador_PR + gradiente[m]*(gradiente[m] - grad_ant[m]);
    }

    // Na primeira iteração, o fator beta será 0
    if(cont!=0){
        // Fórmula de Polak-Ribière
        beta = numerador_PR / escalar_ant;
        // Se o fator se tornar negativo, ele é retornado a 0
        if(beta < 0){
            beta = 0.0;
        }
    } 
    // Determinação do vetor direção
    for(int m=0; m<NUM_RESIDS; m++){
        direcao[m] = -gradiente[m] + beta*direcao[m];
    }
    
    // Cópia do escalar antes da atualização
    escalar_ant = escalar_atual;

    // Cópia do vetor gradiente antes da atualização
    for(int m=0; m<NUM_RESIDS; m++){
        grad_ant[m] = gradiente[m];
    }
}

// Iniciando função principal do código
int main (){

    // Criando marcadores para realizar a medição do tempo de execução do código
    clock_t tempo_i, tempo_f;
    double tempo_tot;
    
    // Chamando a função que configura o sistema de barras e linhas de transmissão
    setup_sep();

    printf("\n\nIniciando metodo do Gradiente Conjuugado para resolucao de sistema de potencia IEEE 9 barras\n\n\n");
    // Marcação inicial de tempo 
    tempo_i = clock();
    
    // Iniciando o laço de repetição do método
    while(precisao > Erro && cont < 1000){

        // Inicia-se o método com a atualização dos resíduos
        calc_resids();

        // Percorrendo a matriz de admitâncias para realizar o cálculo das submatrizes de derivadas 
        for(int i=0; i<NUM_BARRAS; i++){

            // Se a barra em questão for a Slack, ela é ignorada
            if (Barra[i].tipo == SLACK){
            continue;
            }

            for(int l=0; l<NUM_BARRAS; l++){
                // Ignora novamente a Slack
                if (Barra[l].tipo == SLACK){
                continue;
                }

                G = creal(Ybus[i][l]);
                B = cimag(Ybus[i][l]);
                theta = Barra[i].Arg_V - Barra[l].Arg_V;

                // Determinando os termos de H, N, M e L fora da diagonal principal
                if(i!=l){
                    H[i][l] = Barra[i].Mod_V * Barra[l].Mod_V * (G*sin(theta) - B*cos(theta));
                    N[i][l] = Barra[i].Mod_V * (G*cos(theta) + B*sin(theta));
                    M[i][l] = -Barra[i].Mod_V * Barra[l].Mod_V * (G*cos(theta) + B*sin(theta));
                    L[i][l] = Barra[i].Mod_V * (G*sin(theta) - B*cos(theta));
                } 
                // Determinando os valores das submatrizes para a diagonal principal (i=l)
                else {
                    H[i][i] = -Q_calc[i] - Barra[i].Mod_V*Barra[i].Mod_V*B;
                    N[i][i] = P_calc[i]/Barra[i].Mod_V + Barra[i].Mod_V*G;
                    M[i][i] = P_calc[i] - Barra[i].Mod_V*Barra[i].Mod_V*G;
                    L[i][i] = Q_calc[i]/Barra[i].Mod_V - Barra[i].Mod_V*B;
                }

            }
            
        }

        // Adicionando a matriz H à matriz Jacobiana, começando da linha 1 e coluna 1
        // A H é 8x8, já que há 8 barras com dados de P e 8 barras sem dados de ângulo 
        lin_J = 0;
        for(int j=0; j<NUM_BARRAS; j++){
            col_J = 0;
            if(Barra[j].tipo == SLACK){
                continue;
                }
            for(int k=0; k<NUM_BARRAS; k++){
                if(Barra[k].tipo == SLACK){
                continue;
                }
                J[lin_J][col_J] = H[j][k];
                col_J++;
            }
            lin_J++;
        }

        // Adicionando a matriz N à matriz Jacobiana, começando da linha 1 e coluna 9
        // A N é 8x6, já que há 8 barras com dados de P e 6 barras sem dados de V
        lin_J = 0;
        for(int j=0; j<NUM_BARRAS; j++){
            col_J = 8;
            if(Barra[j].tipo == SLACK){
                continue;
            }
            for(int k=0; k<NUM_BARRAS; k++){
                // Ignora Slack e PV para dados de V
                if(Barra[k].tipo == SLACK || Barra[k].tipo == PV){
                continue;
                }
                J[lin_J][col_J] = N[j][k];
                col_J++;
                }
            lin_J++;
        }
        // Adicionando a matriz M à matriz Jacobiana, começando da linha 9 e coluna 1
        // A M é 6x8, já que há 6 barras com dados de Q e 8 barras sem dados de ângulo   
        lin_J = 8;
        for(int j=0; j<NUM_BARRAS; j++){
            col_J = 0;
            // Ignora Slack e PV para dados de Q
            if(Barra[j].tipo == SLACK || Barra[j].tipo == PV){
                continue;
            }
            for(int k=0; k<NUM_BARRAS; k++){
                if(Barra[k].tipo == SLACK){
                continue;
                }
                J[lin_J][col_J] = M[j][k];
                col_J++;
            }
            lin_J++;
        }
        // Adicionando a matriz L à matriz Jacobiana, começando da linha 9 e coluna 9
        // A L é 6X6, já que há 6 barras com dados de Q e 6 barras sem dados de V
        lin_J = 8;
        for(int j=0; j<NUM_BARRAS; j++){
            col_J = 8;
            // Ignora Slack e PV para dados de Q
            if(Barra[j].tipo == SLACK || Barra[j].tipo == PV){
                continue;
            }
            for(int k=0; k<NUM_BARRAS; k++){
                // Ignora Slack e Pv para dados de V
                if(Barra[k].tipo == SLACK || Barra[k].tipo == PV){
                continue;
                }
                J[lin_J][col_J] = L[j][k];
                col_J++;
            }
            lin_J++;
        }

        calc_grad();
        
        // Aplicando o teste de Armijo para determinar o valor de alpha
        // Determinando a função objetivo ou "erro global" e a inclinação da "descida" em que há maior variação
        double erro_global = 0.0;
        double inclin = 0.0;
        double erro_novo = 0.0;
        // Loop para calcular o erro global do sistema pela soma dos quadrados dos resíduos e cálculo do escalar do gradiente e da direção
        for (int b=0; b<NUM_RESIDS; b++){
            erro_global = erro_global + 0.5 * pow(resids[b], 2);
            inclin = inclin + gradiente[b] * direcao[b];
        }

        // Determinando uma constante de tolerância para o teste e um chute inicial para o valor de alpha
        double c_tol = 0.0001;
        double alpha = 1.0;

        // Criando uma cópia dos valores de módulo e ângulo das barras
        double Mod_prov[NUM_BARRAS];
        double Arg_prov[NUM_BARRAS];
        for(int f=0; f<NUM_BARRAS; f++){
            Mod_prov[f] = Barra[f].Mod_V;
            Arg_prov[f] = Barra[f].Arg_V;
        }

        // Aplicando o teste de Armijo propriamente dito 
        do{
            // Aplicando as correções de ângulo e tensão usando o valor de alpha e o vetor direção
            int indice = 0;
            // Loop para aplicar as correções de ângulos nas barras (exceto Slack)
            for(int i=0; i<NUM_BARRAS; i++){
                if(Barra[i].tipo == SLACK){
                    continue;
                }
                Barra[i].Arg_V = Barra[i].Arg_V + alpha*direcao[indice];
                indice++;
            }
            // Loop para aplicar as correções de tensão nas barras (exceto Slack e PV)
            for(int i=0; i<NUM_BARRAS; i++){
                if(Barra[i].tipo == SLACK || Barra[i].tipo == PV){
                    continue;
                }
                Barra[i].Mod_V = Barra[i].Mod_V + alpha*direcao[indice];
                indice++;
            }

            // Calculando novamente os resíduos de potência
            calc_resids();
            erro_novo = 0.0;
            // Calcula-se novamente os resíduos de potência, usando os valores de módulo e ângulos corrigidos com alpha e a direção 
            for (int b=0; b<NUM_RESIDS; b++){
                erro_novo = erro_novo + 0.5 * pow(resids[b], 2);
            }
            // Se o valor de alpha for inadequado, ele é dividido pela metade e as tensões e ângulos são restaurados aos valores originais
            if(erro_novo > (erro_global + c_tol*alpha*inclin)){
                alpha = alpha * 0.5;
                for(int f=0; f<NUM_BARRAS; f++){
                    Barra[f].Mod_V = Mod_prov[f];
                    Barra[f].Arg_V = Arg_prov[f];
                }
            }

        // O loop dura enquanto o erro dos resíduos novos for maior que o erro dos resíduos antigos + correção de alpha
        } while(erro_novo > (erro_global + c_tol*alpha*inclin));

        // Calculando as tensões complexas das barras ao fim da iteração
        for(int j=0; j<NUM_BARRAS; j++){
            Barra[j].V = Barra[j].Mod_V * cos(Barra[j].Arg_V) + I * Barra[j].Mod_V * sin(Barra[j].Arg_V);
        }

        cont++;

        // Se o sistema não convergir em 1000 iterações, o método é encerrado e a não convergência até aquele ponto é declarada
        if(cont == 1000){
            printf("O metodo do Gradiente Conjugado nao convergiu para a configuracao atual em 1000 iteracoes");
            break;
        }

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
            double complex p_linha_tot = 0.0 + 0.0*I;

            // Impressão dos resultados obtidos em relação ao número de iterações, tempo consumido e variáveis do sistema determinadas
            printf("O metodo do Gradiente Conjugado convergiu usando um total de %d iteracoes, alcancando precisao de %.12lf.\n", cont, precisao);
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

    }
    printf("\n\n");

    return 0;
}