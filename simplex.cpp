#include <iostream>
#include <vector>
#include <string>
#include <cmath>
#include <iomanip>

using namespace std;

const double EPS = 1e-9;
const double EPS_ZERO = 1e-7;

// =======================================================================
// MÓDULO 1: Modelo de Entrada
// =======================================================================
struct ModeloPL {
    int n, m;
    string sentido;
    vector<double> C;
    vector<vector<double>> A;
    vector<string> OP;
    vector<double> B;

    bool ler_entrada() {
        if (!(cin >> n >> m)) return false;
        cin >> sentido;
        
        C.resize(n);
        for (int i = 0; i < n; ++i) cin >> C[i];

        A.assign(m, vector<double>(n));
        OP.resize(m);
        B.resize(m);

        for (int i = 0; i < m; ++i) {
            for (int j = 0; j < n; ++j) cin >> A[i][j];
            cin >> OP[i] >> B[i];
        }
        return true;
    }
};

// =======================================================================
// MÓDULO 2: Resolvedor Simplex
// =======================================================================
class ResolvedorSimplex {
private:
    ModeloPL pl;
    bool passo_a_passo;
    bool usar_bigm;
    
    int total_variaveis;
    int num_folgas, num_artificiais;
    
    vector<vector<double>> matriz;    
    vector<int> vars_basicas;         
    vector<string> nomes_vars;
    vector<bool> colunas_validas;       
    
    vector<int> indices_folga;
    vector<int> indices_artificiais;

    int iteracoes_fase1 = 0;
    int iteracoes_fase2 = 0;
    
    enum Status { OTIMA, INVIAVEL, ILIMITADA, NAO_RESOLVIDO };
    Status status = NAO_RESOLVIDO;

    double ajustar_zero(double valor) const {
        return (abs(valor) < EPS) ? 0.0 : valor;
    }

    void normalizar_ld() {
        for (int i = 0; i < pl.m; ++i) {
            if (pl.B[i] < 0) {
                pl.B[i] = -pl.B[i];
                for (int j = 0; j < pl.n; ++j) pl.A[i][j] = -pl.A[i][j];
                if (pl.OP[i] == "<=") pl.OP[i] = ">=";
                else if (pl.OP[i] == ">=") pl.OP[i] = "<=";
            }
        }
    }

    void configurar_variaveis() {
        num_folgas = 0;
        num_artificiais = 0;
        indices_folga.assign(pl.m, -1);
        indices_artificiais.assign(pl.m, -1);

        for (int i = 0; i < pl.m; ++i) {
            if (pl.OP[i] == "<=") {
                indices_folga[i] = pl.n + num_folgas++;
            } else if (pl.OP[i] == ">=") {
                indices_folga[i] = pl.n + num_folgas++;
                indices_artificiais[i] = num_artificiais++;
            } else if (pl.OP[i] == "=" || pl.OP[i] == "==") {
                indices_artificiais[i] = num_artificiais++;
            }
        }

        total_variaveis = pl.n + num_folgas + num_artificiais;
        nomes_vars.resize(total_variaveis);
        
        for (int i = 0; i < pl.n; ++i) nomes_vars[i] = "x" + to_string(i + 1);
        for (int i = 0; i < pl.m; ++i) {
            if (indices_folga[i] != -1) {
                string prefixo = (pl.OP[i] == "<=") ? "s" : "e";
                nomes_vars[indices_folga[i]] = prefixo + to_string(i + 1);
            }
            if (indices_artificiais[i] != -1) {
                indices_artificiais[i] += pl.n + num_folgas;
                nomes_vars[indices_artificiais[i]] = "a" + to_string(i + 1);
            }
        }
    }

    void construir_tableau_inicial() {
        matriz.assign(pl.m + 1, vector<double>(total_variaveis + 1, 0.0));
        vars_basicas.resize(pl.m);
        colunas_validas.assign(total_variaveis, true);

        for (int i = 0; i < pl.m; ++i) {
            for (int j = 0; j < pl.n; ++j) matriz[i][j] = pl.A[i][j];
            matriz[i][total_variaveis] = pl.B[i];
            
            if (pl.OP[i] == "<=") {
                matriz[i][indices_folga[i]] = 1.0;
                vars_basicas[i] = indices_folga[i];
            } else if (pl.OP[i] == ">=") {
                matriz[i][indices_folga[i]] = -1.0;
                matriz[i][indices_artificiais[i]] = 1.0;
                vars_basicas[i] = indices_artificiais[i];
            } else {
                matriz[i][indices_artificiais[i]] = 1.0;
                vars_basicas[i] = indices_artificiais[i];
            }
        }
    }

    int obter_coluna_entrada() {
        int col_entrada = -1;
        double min_c = -EPS;
        
        for (int j = 0; j < total_variaveis; ++j) {
            if (colunas_validas[j] && matriz[pl.m][j] < min_c) {
                min_c = matriz[pl.m][j];
                col_entrada = j; 
            }
        }
        return col_entrada;
    }

    int obter_linha_saida(int col_entrada) {
        int linha_saida = -1;
        double min_razao = 1e18;
        
        for (int i = 0; i < pl.m; ++i) {
            if (matriz[i][col_entrada] > EPS) {
                double razao = matriz[i][total_variaveis] / matriz[i][col_entrada];
                if (razao < min_razao - EPS) {
                    min_razao = razao;
                    linha_saida = i;
                }
            }
        }
        return linha_saida;
    }

    void pivotar(int l, int c) {
        double pivo = matriz[l][c];
        for (int j = 0; j <= total_variaveis; ++j) matriz[l][j] /= pivo;
        vars_basicas[l] = c;

        for (int i = 0; i <= pl.m; ++i) {
            if (i != l) {
                double fator = matriz[i][c];
                for (int j = 0; j <= total_variaveis; ++j) {
                    matriz[i][j] -= fator * matriz[l][j];
                }
            }
        }
    }

    int executar_loop_simplex(string nome_fase) {
        int iteracoes = 0;
        if (passo_a_passo) imprimir_tableau(nome_fase, iteracoes);

        while (true) {
            int col_entrada = obter_coluna_entrada();
            if (col_entrada == -1) break;

            int linha_saida = obter_linha_saida(col_entrada);
            if (linha_saida == -1) return -1; // Ilimitado

            if (passo_a_passo) {
                printf("Entra: %s, Sai: %s\n", 
                       nomes_vars[col_entrada].c_str(), 
                       nomes_vars[vars_basicas[linha_saida]].c_str());
                       
                printf("Pivo: linha %d, coluna %s (valor %.6f)\n", 
                       linha_saida + 1, 
                       nomes_vars[col_entrada].c_str(), 
                       ajustar_zero(matriz[linha_saida][col_entrada]));
            }

            pivotar(linha_saida, col_entrada);
            iteracoes++;
            
            if (passo_a_passo) imprimir_tableau(nome_fase, iteracoes);
        }
        return iteracoes;
    }

    void limpar_artificiais() {
        for (int i = 0; i < pl.m; ) {
            bool eh_art = false;
            for (int a : indices_artificiais) {
                if (a != -1 && vars_basicas[i] == a) {
                    eh_art = true; break;
                }
            }

            if (eh_art) {
                int col_alvo = -1;
                for (int j = 0; j < pl.n + num_folgas; ++j) {
                    if (abs(matriz[i][j]) > EPS) {
                        col_alvo = j; break;
                    }
                }

                if (col_alvo != -1) {
                    pivotar(i, col_alvo);
                    i++;
                } else {
                    matriz.erase(matriz.begin() + i);
                    vars_basicas.erase(vars_basicas.begin() + i);
                    pl.m--;
                }
            } else {
                i++;
            }
        }

        for (int a : indices_artificiais) {
            if (a != -1) colunas_validas[a] = false;
        }
    }

    void executar_duas_fases() {
        /* CANONICALIZAÇÃO DA LINHA Z (FASE 1):
        A função objetivo da Fase 1 visa minimizar a soma das variáveis artificiais (W).
        Ao inicializar o tableau, as variáveis artificiais começam na base, mas a linha Z 
        não reflete um custo reduzido de zero para elas. Subtraímos a linha de cada 
        restrição correspondente da linha Z para restaurar a identidade da base.
        */
        if (num_artificiais > 0) {
            for (int i = 0; i < pl.m; ++i) {
                if (indices_artificiais[i] != -1) {
                    for (int j = 0; j <= total_variaveis; ++j) matriz[pl.m][j] -= matriz[i][j];
                }
            }
            // Assegura explicitamente que as colunas artificiais tenham custo 0 na linha Z
            for (int a : indices_artificiais) {
                if (a != -1) matriz[pl.m][a] = 0.0;
            }

            if (passo_a_passo) cout << "\n=== FASE 1 ===" << endl;
            iteracoes_fase1 = executar_loop_simplex("Fase 1");

            /* TRANSIÇÃO DE FASES (Verificação de viabilidade):
            w_estrela guarda o valor final da função objetivo artificial (armazenado em -matriz[m][total_variaveis]).
            Se w_estrela > 0, significa que não foi possível zerar todas as variáveis artificiais; 
            logo, o problema original não possui solução factível.
            */
            double w_estrela = ajustar_zero(-matriz[pl.m][total_variaveis]);
            if (passo_a_passo) printf("w = %.6f\n", w_estrela);

            if (w_estrela > EPS_ZERO) {
                status = INVIAVEL;
                return;
            }
            // Caso W=0, as variáveis artificiais são removidas ou pivotadas para fora da base.
            limpar_artificiais();
        } else if (passo_a_passo) {
            cout << "\n=== FASE 1 ===" << endl;
            cout << "Fase 1 dispensada (modelo ja possui base viavel inicial sem variaveis artificiais)." << endl;
        }

        /*
        TRANSIÇÃO DE FASES (Limpeza da Linha Z):
        Zera os resquícios da função artificial W na linha Z para preparar o tableau original.
        */
        for (int j = 0; j <= total_variaveis; ++j) matriz[pl.m][j] = 0.0;
        /*Carrega a função objetivo original (C) na linha Z. 
        Multiplica por -1 se o sentido for de Maximização.*/
        for (int j = 0; j < pl.n; ++j) {
            matriz[pl.m][j] = (pl.sentido == "MAX") ? -pl.C[j] : pl.C[j];
        }

        /*CANONICALIZAÇÃO DA LINHA Z (FASE 2):
        As variáveis que estão atualmente na base (encontradas ao final da Fase 1) 
        podem ter coeficientes diferentes de zero na função objetivo original.
        Para validá-las como variáveis básicas no tableau, seu custo reduzido deve ser zero.
        Realizamos operações elementares de linha, subtraindo o múltiplo apropriado da 
        linha da variável básica da linha Z.*/
        for (int i = 0; i < pl.m; ++i) {
            int var_b = vars_basicas[i];
            if (abs(matriz[pl.m][var_b]) > EPS) {
                double fator = matriz[pl.m][var_b];
                for (int j = 0; j <= total_variaveis; ++j) {
                    matriz[pl.m][j] -= fator * matriz[i][j];
                }
            }
        }

        if (passo_a_passo) cout << "\n=== FASE 2 ===" << endl;
        iteracoes_fase2 = executar_loop_simplex("Fase 2");

        if (iteracoes_fase2 == -1) status = ILIMITADA;
        else status = OTIMA;
    }

    void executar_bigm() {
        const double M = 1000000.0; // Penalidade Big-M
        
        for (int j = 0; j <= total_variaveis; ++j) matriz[pl.m][j] = 0.0;
        
        for (int j = 0; j < pl.n; ++j) {
            matriz[pl.m][j] = (pl.sentido == "MAX") ? -pl.C[j] : pl.C[j];
        }
        
        for (int a : indices_artificiais) {
            if (a != -1) matriz[pl.m][a] = M;
        }
        
        for (int i = 0; i < pl.m; ++i) {
            int var_b = vars_basicas[i];
            if (abs(matriz[pl.m][var_b]) > EPS) {
                double fator = matriz[pl.m][var_b];
                for (int j = 0; j <= total_variaveis; ++j) {
                    matriz[pl.m][j] -= fator * matriz[i][j];
                }
            }
        }
        
        if (passo_a_passo) cout << "\n=== FASE UNICA (BIG-M) ===" << endl;
        iteracoes_fase2 = executar_loop_simplex("Big-M");
        
        if (iteracoes_fase2 == -1) {
            status = ILIMITADA;
            return;
        }
        
        bool viavel = true;
        for (int i = 0; i < pl.m; ++i) {
            for (int a : indices_artificiais) {
                if (a != -1 && vars_basicas[i] == a) {
                    if (matriz[i][total_variaveis] > EPS_ZERO) viavel = false;
                }
            }
        }
        
        if (!viavel) {
            status = INVIAVEL;
            return;
        }
        
        limpar_artificiais(); 
        status = OTIMA;
    }

    void imprimir_tableau(string nome_fase, int iter) {
        cout << "\nTableau (" << nome_fase << ", Iteracao " << iter << "):" << endl;
        cout << "Basica\t";
        for (int j = 0; j < total_variaveis; ++j) cout << nomes_vars[j] << "\t";
        cout << "RHS" << endl;

        for (int i = 0; i < pl.m; ++i) {
            cout << nomes_vars[vars_basicas[i]] << "\t";
            for (int j = 0; j <= total_variaveis; ++j) {
                printf("%.6f\t", ajustar_zero(matriz[i][j]));
            }
            cout << endl;
        }
        
        cout << "Z\t";
        for (int j = 0; j <= total_variaveis; ++j) {
            printf("%.6f\t", ajustar_zero(matriz[pl.m][j]));
        }
        cout << endl;
    }

    bool eh_degenerada() {
        for (int i = 0; i < pl.m; ++i) {
            if (abs(matriz[i][total_variaveis]) <= EPS_ZERO) return true;
        }
        return false;
    }

    int encontrar_coluna_alternativa() {
        for (int j = 0; j < pl.n + num_folgas; ++j) {
            if (!colunas_validas[j]) continue;
            
            bool eh_basica = false;
            for (int i = 0; i < pl.m; ++i) {
                if (vars_basicas[i] == j) { eh_basica = true; break; }
            }
            
            if (!eh_basica && abs(matriz[pl.m][j]) <= EPS_ZERO) {
                return j;
            }
        }
        return -1;
    }

public:
    ResolvedorSimplex(const ModeloPL& modelo_entrada, bool passo, bool bigm) 
        : pl(modelo_entrada), passo_a_passo(passo), usar_bigm(bigm) {}

    int obter_total_iteracoes() const {
        return iteracoes_fase1 + iteracoes_fase2;
    }

    void resolver() {
        normalizar_ld();
        configurar_variaveis();
        construir_tableau_inicial();

        if (usar_bigm) executar_bigm();
        else executar_duas_fases();
    }

    void imprimir_resultados(bool imprimir_dual) {
        if (status == INVIAVEL) {
            cout << "STATUS: INVIAVEL\n";
            return;
        }
        if (status == ILIMITADA) {
            cout << "STATUS: ILIMITADA\n";
            return;
        }

        cout << "STATUS: OTIMA\n";
        
        double Z_otimo = matriz[pl.m][total_variaveis];
        if (pl.sentido == "MIN") Z_otimo = -Z_otimo;
        printf("Z: %.6f\n", ajustar_zero(Z_otimo));

        vector<double> X(pl.n, 0.0);
        for (int i = 0; i < pl.m; ++i) {
            if (vars_basicas[i] < pl.n) X[vars_basicas[i]] = matriz[i][total_variaveis];
        }
        
        cout << "X:";
        for (int j = 0; j < pl.n; ++j) {
            printf(" %.6f", ajustar_zero(X[j]));
        }
        cout << "\n";

        int col_alt = encontrar_coluna_alternativa();
        cout << "MULTIPLAS: " << (col_alt != -1 ? "SIM\n" : "NAO\n");
        cout << "DEGENERADA: " << (eh_degenerada() ? "SIM\n" : "NAO\n");
        cout << "ITERACOES: " << iteracoes_fase1 << " " << iteracoes_fase2 << "\n";

        if (col_alt != -1) {
            int l = obter_linha_saida(col_alt);
            if (l == -1) {
                cout << "ALTERNATIVA: RAIO\n";
            } else {
                pivotar(l, col_alt);
                vector<double> X_alt(pl.n, 0.0);
                for (int i = 0; i < pl.m; ++i) {
                    if (vars_basicas[i] < pl.n) X_alt[vars_basicas[i]] = matriz[i][total_variaveis];
                }
                cout << "ALTERNATIVA:";
                for (int j = 0; j < pl.n; ++j) {
                    printf(" %.6f", ajustar_zero(X_alt[j]));
                }
                cout << "\n";
            }
        }
        
        if (imprimir_dual) {
            cout << "DUAL:";
            for (int j = pl.n; j < pl.n + num_folgas; ++j) {
                printf(" %.6f", ajustar_zero(matriz[pl.m][j]));
            }
            cout << "\n";
        }
    }
};

// =======================================================================
// MÓDULO 3: Main
// =======================================================================
int main(int argc, char* argv[]) {
    bool passo_a_passo = false;
    bool usar_bigm = false;
    bool imprimir_dual = false;
    
    for (int i = 1; i < argc; ++i) {
        string arg = argv[i];
        if (arg == "-t") passo_a_passo = true;
        if (arg == "-bigm") usar_bigm = true;
        if (arg == "-dual") imprimir_dual = true;
    }

    ModeloPL modelo;
    if (!modelo.ler_entrada()) return 0;

    if (usar_bigm) {
        ResolvedorSimplex resolvedor_df(modelo, false, false);
        resolvedor_df.resolver();
        int iteracoes_df = resolvedor_df.obter_total_iteracoes() + 1;

        ResolvedorSimplex resolvedor_bm(modelo, passo_a_passo, true);
        if (passo_a_passo) {
            cout << "\n========================================\n"
                 << "      RESOLUCAO PELO METODO BIG-M      \n"
                 << "========================================\n";
        }
        resolvedor_bm.resolver();
        int iteracoes_bm = resolvedor_bm.obter_total_iteracoes() + 1;

        if (passo_a_passo) {
            cout << "\n=== COMPARATIVO DE ITERACOES ===" << endl;
            cout << "Duas Fases: " << iteracoes_df << " iteracao(oes)" << endl;
            cout << "Big-M:      " << iteracoes_bm << " iteracao(oes)" << endl;
            cout << "================================\n" << endl;
        }

        resolvedor_bm.imprimir_resultados(imprimir_dual);
    } else {
        ResolvedorSimplex resolvedor(modelo, passo_a_passo, false);
        resolvedor.resolver();
        resolvedor.imprimir_resultados(imprimir_dual);
    }

    return 0;
}