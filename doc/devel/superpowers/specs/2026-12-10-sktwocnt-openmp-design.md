# sktwocnt: OpenMP no laço de distâncias

## Por quê
Acelerar o `sktwocnt` no ajuste do dftb_sk_gen sem `mpirun` e sem o wrapper `twocnt_parallel.py` (que só divide
os funcionais locais). Nós do cluster: 32–72 threads; máquina de teste: 24 threads.

## Objetivos / não-objetivos
- Objetivo: `sktwocnt` usa `OMP_NUM_THREADS` threads, tabelas idênticas (máx. ~1e-12) com 1 ou N threads,
  inclusive híbridos (LC/CAM/global); combina com o MPI do original (processos × threads).
- Não-objetivos agora: OpenMP no laço de pontos de quadratura, slateratom, skgen, GPU.
- Anti-objetivo: tabelas diferentes conforme o número de threads.
- O ajuste do wrapper no dftb_sk_gen (passar `OMP_NUM_THREADS=split` em vez de dividir a grade) é um passo
  seguinte, em outro repositório.

## Abordagens consideradas
- **A. OpenMP no laço de distâncias (escolhida).** Cada distância é calculada inteira por uma thread e grava a
  própria coluna do buffer: mesma ordem das somas, mesmas tabelas. Reaproveita a lógica de bloco do MPI.
- B. OpenMP no laço de pontos: paralelismo fino, mas exige fatiar as chamadas vetoriais da libXC e muda a ordem
  das somas. Fica para depois, se o perfil pedir.
- C. Só MPI/wrapper: sem mudança no Fortran, mas híbridos continuam seriais e o `mpirun` atrapalha no ajuste.

## Desenho
- CMake: opção `WITH_OMP` (padrão TRUE, como no DFTB+), `find_package(OpenMP)` e `OpenMP::OpenMP_Fortran` na
  biblioteca e no programa do sktwocnt.
- `twocnt.F90`, `get_twocenter_integrals`:
  - `nThreads = omp_get_max_threads()` via sentinela `!$` (1 sem OpenMP).
  - Tamanho do bloco: o critério `tCoresExceedBatch` passa a usar `nProcs * nThreads` em vez de `nProcs`; o
    `cropData` existente corta o excesso, como já faz para o MPI.
  - `!$omp parallel do schedule(dynamic)` em `lpDist`, com `dist`, `grid1`, `grid2`, `dots`, `weights` privados e
    `beckeInt` `firstprivate` (só componentes allocatable, cópia profunda; usado só nos híbridos).
  - `dist` após o laço = maior distância do bloco, calculada explicitamente (hoje vem da última iteração), antes do
    `allreduce(MPI_MAX)`.
- Estado compartilhado só de leitura dentro do laço: objetos da libXC (avaliação é thread-safe), tabelas de Gaunt
  (escritas só no `initGaunt`), átomos, quadraturas, `imap`. Conferir as intenções no plano.

## Verificação
- Tabelas: 1 thread × 24 threads × binário atual, máx. ~1e-12, em Si, Ge (grade fina), Mo-Mo/Mo-S, Fe e nos
  casos de `test/prog/sktable` (LDA/GGA/LCY/HYB/CAMY, comprimento fixo e dinâmico).
- `ctest` com `OMP_NUM_THREADS=4`; build com `WITH_OMP=FALSE` e com `WITH_MPI=TRUE` (MPI × OpenMP).
- Tempo vs. threads (1, 4, 12, 24) no Si e no Ge.

## Deixado ao implementador
Mensagens "Calculating dimer distance" podem sair fora de ordem com threads (aceitável).
