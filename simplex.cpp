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
struct LPModel {
    int n, m;
    string sentido;
    vector<double> C;
    vector<vector<double>> A;
    vector<string> OP;
    vector<double> B;

    bool read_input() {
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
class SimplexSolver {
private:
    LPModel lp;
    bool step_by_step;
    bool use_bigm;
    
    int total_vars;
    int num_slacks, num_arts;
    
    vector<vector<double>> mat;    
    vector<int> basic_var;         
    vector<string> var_name;
    vector<bool> valid_cols;       
    
    vector<int> slack_idx;
    vector<int> art_idx;

    int phase1_iters = 0;
    int phase2_iters = 0;
    
    enum Status { OTIMA, INVIAVEL, ILIMITADA, NAO_RESOLVIDO };
    Status status = NAO_RESOLVIDO;

    double fix_zero(double val) const {
        return (abs(val) < EPS) ? 0.0 : val;
    }

    void normalize_rhs() {
        for (int i = 0; i < lp.m; ++i) {
            if (lp.B[i] < 0) {
                lp.B[i] = -lp.B[i];
                for (int j = 0; j < lp.n; ++j) lp.A[i][j] = -lp.A[i][j];
                if (lp.OP[i] == "<=") lp.OP[i] = ">=";
                else if (lp.OP[i] == ">=") lp.OP[i] = "<=";
            }
        }
    }

    void setup_variables() {
        num_slacks = 0;
        num_arts = 0;
        slack_idx.assign(lp.m, -1);
        art_idx.assign(lp.m, -1);

        for (int i = 0; i < lp.m; ++i) {
            if (lp.OP[i] == "<=") {
                slack_idx[i] = lp.n + num_slacks++;
            } else if (lp.OP[i] == ">=") {
                slack_idx[i] = lp.n + num_slacks++;
                art_idx[i] = num_arts++;
            } else if (lp.OP[i] == "=" || lp.OP[i] == "==") {
                art_idx[i] = num_arts++;
            }
        }

        total_vars = lp.n + num_slacks + num_arts;
        var_name.resize(total_vars);
        
        for (int i = 0; i < lp.n; ++i) var_name[i] = "x" + to_string(i + 1);
        int s_cnt = 1, a_cnt = 1;
        for (int i = 0; i < lp.m; ++i) {
            if (slack_idx[i] != -1) {
                string prefix = (lp.OP[i] == "<=") ? "s" : "e";
                var_name[slack_idx[i]] = prefix + to_string(i + 1);
            }
            if (art_idx[i] != -1) {
                art_idx[i] += lp.n + num_slacks;
                var_name[art_idx[i]] = "a" + to_string(i + 1);
            }
        }
    }

    void build_initial_tableau() {
        mat.assign(lp.m + 1, vector<double>(total_vars + 1, 0.0));
        basic_var.resize(lp.m);
        valid_cols.assign(total_vars, true);

        for (int i = 0; i < lp.m; ++i) {
            for (int j = 0; j < lp.n; ++j) mat[i][j] = lp.A[i][j];
            mat[i][total_vars] = lp.B[i];
            
            if (lp.OP[i] == "<=") {
                mat[i][slack_idx[i]] = 1.0;
                basic_var[i] = slack_idx[i];
            } else if (lp.OP[i] == ">=") {
                mat[i][slack_idx[i]] = -1.0;
                mat[i][art_idx[i]] = 1.0;
                basic_var[i] = art_idx[i];
            } else {
                mat[i][art_idx[i]] = 1.0;
                basic_var[i] = art_idx[i];
            }
        }
    }

    int get_entering_column() {
        int entering_col = -1;
        double min_c = -EPS;
        
        for (int j = 0; j < total_vars; ++j) {
            if (valid_cols[j] && mat[lp.m][j] < min_c) {
                min_c = mat[lp.m][j];
                entering_col = j; // Desempate por índice
            }
        }
        return entering_col;
    }

    int get_leaving_row(int entering_col) {
        int leaving_row = -1;
        double min_ratio = 1e18;
        
        for (int i = 0; i < lp.m; ++i) {
            if (mat[i][entering_col] > EPS) {
                double ratio = mat[i][total_vars] / mat[i][entering_col];
                if (ratio < min_ratio - EPS) {
                    min_ratio = ratio;
                    leaving_row = i;
                }
            }
        }
        return leaving_row;
    }

    void pivot(int r, int c) {
        double pivo = mat[r][c];
        for (int j = 0; j <= total_vars; ++j) mat[r][j] /= pivo;
        basic_var[r] = c;

        for (int i = 0; i <= lp.m; ++i) {
            if (i != r) {
                double factor = mat[i][c];
                for (int j = 0; j <= total_vars; ++j) {
                    mat[i][j] -= factor * mat[r][j];
                }
            }
        }
    }

    int execute_simplex_loop(string phase_name) {
        int iters = 0;
        if (step_by_step) print_tableau(phase_name, iters);

        while (true) {
            int entering_col = get_entering_column();
            if (entering_col == -1) break;

            int leaving_row = get_leaving_row(entering_col);
            if (leaving_row == -1) return -1; // Ilimitado

            if (step_by_step) {
                printf("Entra: %s, Sai: %s\n", 
                       var_name[entering_col].c_str(), 
                       var_name[basic_var[leaving_row]].c_str());
                       
                printf("Pivo: linha %d, coluna %s (valor %.6f)\n", 
                       leaving_row + 1, 
                       var_name[entering_col].c_str(), 
                       fix_zero(mat[leaving_row][entering_col]));
            }

            pivot(leaving_row, entering_col);
            iters++;
            
            if (step_by_step) print_tableau(phase_name, iters);
        }
        return iters;
    }

    // Unifica o tratamento de restrições redundantes (artificiais em base com valor zero) 
    // após o fim da Fase 1 ou no fim do Big-M
    void cleanup_artificials() {
        for (int i = 0; i < lp.m; ) {
            bool is_art = false;
            for (int a : art_idx) {
                if (a != -1 && basic_var[i] == a) {
                    is_art = true; break;
                }
            }

            if (is_art) {
                int target_col = -1;
                for (int j = 0; j < lp.n + num_slacks; ++j) {
                    if (abs(mat[i][j]) > EPS) {
                        target_col = j; break;
                    }
                }

                if (target_col != -1) {
                    pivot(i, target_col);
                    i++;
                } else {
                    mat.erase(mat.begin() + i);
                    basic_var.erase(basic_var.begin() + i);
                    lp.m--;
                }
            } else {
                i++;
            }
        }

        for (int a : art_idx) {
            if (a != -1) valid_cols[a] = false;
        }
    }

    void run_two_phases() {
        // ======= FASE 1 =======
        if (num_arts > 0) {
            for (int i = 0; i < lp.m; ++i) {
                if (art_idx[i] != -1) {
                    for (int j = 0; j <= total_vars; ++j) mat[lp.m][j] -= mat[i][j];
                }
            }
            for (int a : art_idx) {
                if (a != -1) mat[lp.m][a] = 0.0;
            }

            if (step_by_step) cout << "\n=== FASE 1 ===" << endl;
            phase1_iters = execute_simplex_loop("Fase 1");

            double w_star = fix_zero(-mat[lp.m][total_vars]);
            if (step_by_step) printf("w = %.6f\n", w_star);

            if (w_star > EPS_ZERO) {
                status = INVIAVEL;
                return;
            }

            cleanup_artificials();
        } else if (step_by_step) {
            cout << "\n=== FASE 1 ===" << endl;
            cout << "Fase 1 dispensada (modelo ja possui base viavel inicial sem variaveis artificiais)." << endl;
        }

        // ======= FASE 2 =======
        for (int j = 0; j <= total_vars; ++j) mat[lp.m][j] = 0.0;
        
        for (int j = 0; j < lp.n; ++j) {
            mat[lp.m][j] = (lp.sentido == "MAX") ? -lp.C[j] : lp.C[j];
        }
        
        for (int i = 0; i < lp.m; ++i) {
            int b_var = basic_var[i];
            if (abs(mat[lp.m][b_var]) > EPS) {
                double factor = mat[lp.m][b_var];
                for (int j = 0; j <= total_vars; ++j) {
                    mat[lp.m][j] -= factor * mat[i][j];
                }
            }
        }

        if (step_by_step) cout << "\n=== FASE 2 ===" << endl;
        phase2_iters = execute_simplex_loop("Fase 2");

        if (phase2_iters == -1) status = ILIMITADA;
        else status = OTIMA;
    }

    void run_bigm() {
        const double M = 1000000.0; // Penalidade Big-M
        
        for (int j = 0; j <= total_vars; ++j) mat[lp.m][j] = 0.0;
        
        // Zera penalidade base (se MAX, -C; se MIN, C)
        for (int j = 0; j < lp.n; ++j) {
            mat[lp.m][j] = (lp.sentido == "MAX") ? -lp.C[j] : lp.C[j];
        }
        
        // Atribui penalidade M para as variáveis artificiais no Tableau de Z
        for (int a : art_idx) {
            if (a != -1) mat[lp.m][a] = M;
        }
        
        // Canonicalização das artificiais
        for (int i = 0; i < lp.m; ++i) {
            int b_var = basic_var[i];
            if (abs(mat[lp.m][b_var]) > EPS) {
                double factor = mat[lp.m][b_var];
                for (int j = 0; j <= total_vars; ++j) {
                    mat[lp.m][j] -= factor * mat[i][j];
                }
            }
        }
        
        if (step_by_step) cout << "\n=== FASE UNICA (BIG-M) ===" << endl;
        phase2_iters = execute_simplex_loop("Big-M");
        
        if (phase2_iters == -1) {
            status = ILIMITADA;
            return;
        }
        
        // Verifica viabilidade observando se alguma artificial permaneceu > 0 na base
        bool feasible = true;
        for (int i = 0; i < lp.m; ++i) {
            for (int a : art_idx) {
                if (a != -1 && basic_var[i] == a) {
                    if (mat[i][total_vars] > EPS_ZERO) feasible = false;
                }
            }
        }
        
        if (!feasible) {
            status = INVIAVEL;
            return;
        }
        
        cleanup_artificials(); // Elimina as que permaneceram em base valendo 0 (redundância)
        status = OTIMA;
    }

    void print_tableau(string phase_name, int iter) {
        cout << "\nTableau (" << phase_name << ", Iteracao " << iter << "):" << endl;
        cout << "Basica\t";
        for (int j = 0; j < total_vars; ++j) cout << var_name[j] << "\t";
        cout << "RHS" << endl;

        for (int i = 0; i < lp.m; ++i) {
            cout << var_name[basic_var[i]] << "\t";
            for (int j = 0; j <= total_vars; ++j) {
                printf("%.6f\t", fix_zero(mat[i][j]));
            }
            cout << endl;
        }
        
        cout << "Z\t";
        for (int j = 0; j <= total_vars; ++j) {
            printf("%.6f\t", fix_zero(mat[lp.m][j]));
        }
        cout << endl;
    }

    bool is_degenerate() {
        for (int i = 0; i < lp.m; ++i) {
            if (abs(mat[i][total_vars]) <= EPS_ZERO) return true;
        }
        return false;
    }

    int find_alternative_column() {
        for (int j = 0; j < lp.n + num_slacks; ++j) {
            if (!valid_cols[j]) continue;
            
            bool is_basic = false;
            for (int i = 0; i < lp.m; ++i) {
                if (basic_var[i] == j) { is_basic = true; break; }
            }
            
            if (!is_basic && abs(mat[lp.m][j]) <= EPS_ZERO) {
                return j;
            }
        }
        return -1;
    }

public:
    SimplexSolver(const LPModel& input_model, bool step, bool bigm) 
        : lp(input_model), step_by_step(step), use_bigm(bigm) {}

    int get_total_iters() const {
        return phase1_iters + phase2_iters;
    }

    void solve() {
        normalize_rhs();
        setup_variables();
        build_initial_tableau();

        if (use_bigm) run_bigm();
        else run_two_phases();
    }

    void print_results(bool print_dual) {
        if (status == INVIAVEL) {
            cout << "STATUS: INVIAVEL\n";
            return;
        }
        if (status == ILIMITADA) {
            cout << "STATUS: ILIMITADA\n";
            return;
        }

        cout << "STATUS: OTIMA\n";
        
        double opt_Z = mat[lp.m][total_vars];
        if (lp.sentido == "MIN") opt_Z = -opt_Z;
        printf("Z: %.6f\n", fix_zero(opt_Z));

        vector<double> X(lp.n, 0.0);
        for (int i = 0; i < lp.m; ++i) {
            if (basic_var[i] < lp.n) X[basic_var[i]] = mat[i][total_vars];
        }
        
        cout << "X:";
        for (int j = 0; j < lp.n; ++j) {
            printf(" %.6f", fix_zero(X[j]));
        }
        cout << "\n";

        int alt_col = find_alternative_column();
        cout << "MULTIPLAS: " << (alt_col != -1 ? "SIM\n" : "NAO\n");
        cout << "DEGENERADA: " << (is_degenerate() ? "SIM\n" : "NAO\n");
        cout << "ITERACOES: " << phase1_iters << " " << phase2_iters << "\n";

        if (alt_col != -1) {
            int r = get_leaving_row(alt_col);
            if (r == -1) {
                cout << "ALTERNATIVA: RAIO\n";
            } else {
                pivot(r, alt_col);
                vector<double> alt_X(lp.n, 0.0);
                for (int i = 0; i < lp.m; ++i) {
                    if (basic_var[i] < lp.n) alt_X[basic_var[i]] = mat[i][total_vars];
                }
                cout << "ALTERNATIVA:";
                for (int j = 0; j < lp.n; ++j) {
                    printf(" %.6f", fix_zero(alt_X[j]));
                }
                cout << "\n";
            }
        }
        
        // Impressão das variáveis duais (preços-sombra) associados às colunas das variáveis de folga/excesso
        if (print_dual) {
            cout << "DUAL:";
            for (int j = lp.n; j < lp.n + num_slacks; ++j) {
                printf(" %.6f", fix_zero(mat[lp.m][j]));
            }
            cout << "\n";
        }
    }
};

// =======================================================================
// MÓDULO 3: Main
// =======================================================================
int main(int argc, char* argv[]) {
    bool step_by_step = false;
    bool use_bigm = false;
    bool print_dual = false;
    
    // Leitura dos argumentos
    for (int i = 1; i < argc; ++i) {
        string arg = argv[i];
        if (arg == "-t") step_by_step = true;
        if (arg == "-bigm") use_bigm = true;
        if (arg == "-dual") print_dual = true;
    }

    LPModel model;
    if (!model.read_input()) return 0;

    if (use_bigm) {
        // Resolve de maneira silenciosa via Duas Fases para recuperar a métrica e permitir a comparação solicitada
        SimplexSolver solver_tp(model, false, false);
        solver_tp.solve();
        int tp_iters = solver_tp.get_total_iters();

        // Resolve ativamente mostrando rastros e executa o método Big-M
        SimplexSolver solver_bm(model, step_by_step, true);
        if (step_by_step) {
            cout << "\n========================================\n"
                 << "      RESOLUCAO PELO METODO BIG-M      \n"
                 << "========================================\n";
        }
        solver_bm.solve();
        int bm_iters = solver_bm.get_total_iters();

        if (step_by_step) {
            cout << "\n=== COMPARATIVO DE ITERACOES ===" << endl;
            cout << "Duas Fases: " << tp_iters << " iteracao(oes)" << endl;
            cout << "Big-M:      " << bm_iters << " iteracao(oes)" << endl;
            cout << "================================\n" << endl;
        }

        // Output canônico respeitando os dados computados pelo Big-M e Duais
        solver_bm.print_results(print_dual);
    } else {
        // Execução padrão via Duas Fases
        SimplexSolver solver(model, step_by_step, false);
        solver.solve();
        solver.print_results(print_dual);
    }

    return 0;
}