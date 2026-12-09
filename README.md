# Resolvedor Simplex em C++

## Como compilar e executar

---

```bash
 g++ -std=c++17 -O2 -Wall -Wextra -o simplex simplex.cpp  #Compilação
```

```bash
./simplex < entrada.txt  #Execucao basica
```

```bash
./simplex -t < entrada.txt  #Execucao passo a passo
```

```bash
./simplex -t -bigm -dual < entrada.txt  #Execucao com flags opcionais
```

## Casos de Teste Próprios

- **`meuteste01.txt`**: Representa um problema de maximização **Caso somente <=**, exercitando a execução direta do algoritmo Simplex em um problema de maximização onde a base viável inicial é construída de imediato utilizando apenas as variáveis de folga.
- **`meuteste02.txt`**: Representa um problema de minimização **Caso restrição >=** aplicado a um modelo de minimização, exercitando a introdução de variáveis de excesso e artificiais, o que exige obrigatoriamente o acionamento de estratégias de inicialização.

## Principais Decisões de Implementação

- Estrutura de Dados do Tableau:
  A matriz matemática foi modelada utilizando um std::vector<std::vector<double>> de tamanho dinâmico (m+1) x (total_vars+1). A última linha acomoda a função objetivo (Z na Fase 2, ou w na Fase 1) e a última coluna representa os termos independentes (RHS). As variáveis que estão na base são controladas por um vetor unidimensional basic_var.
- Transição entre Fases e Restrições Redundantes: Ao fim da Fase 1, se uma variável artificial permanecer na base com valor zero, o algoritmo busca um elemento não-nulo na mesma linha para pivotá-la para fora. Caso todos os coeficientes não artificiais da linha sejam nulos, a restrição é identificada como redundante. A linha e sua variável básica são fisicamente removidas da memória (std::vector::erase), reduzindo o tamanho de m para evitar acessos fora do limite e manter o tableau enxuto.
- Detecção dos Casos Especiais:
  - Inviável: Se, ao final da Fase 1, o custo w for estritamente maior que zero (> 1e-7).
  - Ilimitada: Se, durante a escolha de quem sai da base, todos os coeficientes da coluna pivô forem 0.
  - Múltiplas Soluções: Se existir alguma variável não básica com custo reduzido igual a zero (< 1e-7) na linha Z final.

## Degenerescência e Múltiplas Soluções (Observação Conceitual)

A saída do programa indicará DEGENERADA: SIM se alguma variável básica tiver valor 0 (isto é, |RHS_i| < 1e-7) na tabela ótima.
Embora o critério algébrico adotado para detectar múltiplas soluções seja a presença de um custo reduzido nulo em uma coluna não básica, existe uma limitação geométrica importante nesta definição sob degenerescência: um custo reduzido nulo em coluna não básica não garante um vértice ótimo distinto. Se o problema for degenerado, o pivoteamento extra para buscar a solução alternativa resultará em um passo de tamanho zero. Ou seja, o algoritmo mudará a base algébrica, mas devolverá exatamente o mesmo ponto no espaço geométrico.

## Duas Fases vs. Big-M

O método das Duas Fases é amplamente preferível ao Big-M em implementações computacionais devido à estabilidade numérica. No Big-M, é necessário adotar uma penalidade M arbitrariamente grande (ex: 10^6). Ao misturar números dessa magnitude com coeficientes comuns da função objetivo, as operações de ponto flutuante sofrem severas perdas de precisão devido ao limite de bits da mantissa. O método das Duas Fases contorna esse problema operando separadamente: primeiro minimizando apenas a soma das artificiais (coeficientes em escala de 1), e depois otimizando a função Z original, mantendo a matriz bem condicionada.

## Aplicação das Flags Adicionais (-bigm e -dual)

- -bigm: Quando fornecida (junto a -t), o programa resolve silenciosamente o modelo pelo método das Duas Fases para capturar o número de iterações, e em seguida reconstrói o problema para resolvê-lo passo a passo utilizando o método Big-M. Ao final, imprime um comparativo de desempenho (número de iterações) entre as duas metodologias.
- -dual: Habilita a leitura e impressão dos preços-sombra (variáveis duais) na tabela ótima. O código extrai os custos reduzidos presentes na linha Z referentes às colunas das variáveis de folga e excesso originais.

## Uso da Inteligência Artificial

A IA foi utilizada neste projeto como uma ferramenta de pair programming (parceira de estudos) e depuração ativa:

- Refatoração Estrutural: O código inicial tinha funções isoladas com muitos parâmetros passados por referência. A IA auxiliou na organização orientada a objetos (criando a classe SimplexSolver), centralizando o estado do tableau e tornando as iterações do Simplex mais limpas.
- Depuração Lógica (Fase 1 Inviável): A IA ajudou a identificar um erro de sinal na validação da viabilidade, corrigindo a comparação para garantir que problemas inviáveis gerassem a interrupção correta.
- Gerenciamento de Memória (Segfault): Auxiliou a resolver um erro crítico (Assertion 'n < this->size()' failed) causado pela marcação incorreta de linhas redundantes com índices nulos (-1). A solução correta sugerida foi o uso de .erase() para exclusão física.

## Resumo final do verificar.py

```
--------------------------------------------------------------
  grupo A: 11/11 ok
  grupo B: 7/7 ok
  grupo C: 6/6 ok
  grupo D: 7/7 ok
  grupo E: 22/22 ok
  grupo F: 41/41 ok
  grupo G: 13/13 ok
--------------------------------------------------------------
107 casos executados | 107 ok | 0 com aviso | 0 falhas | 0 pulados | 72.9s
```
