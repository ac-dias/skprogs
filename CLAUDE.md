# skprogs (fork ac-dias/skprogs): otimização de desempenho

Fork de https://github.com/dftbplus/skprogs (LGPL-3.0-or-later), usado pelo dftb_sk_gen
(`/home/adias/work/development/llm_assisted/dftb_sk_gen`, que distribui uma cópia em `third_party/skprogs` e chama
`skgen`, `slateratom`, `sktwocnt`, `collectspinw` como executáveis externos).

## Objetivo
Acelerar o `sktwocnt` (integrais de dois centros, ~55–60% do tempo de uma avaliação do ajuste) e depois o
`slateratom` (compressões dos átomos, ~18 s por compressão do Mo), sem mudar os resultados (tabelas iguais até
~1e-12).

## Fluxo combinado com o dono do fork
1. Trabalhar no branch de teste `speedup-sktwocnt` (nunca direto na `main`).
2. Testar: tabelas `at1-at2.ham.dat`/`at1-at2.over.dat` iguais às do binário atual (diferença máx. ~1e-12) e tempo.
3. Depois de testado: merge na `main` do fork e pull request (no fork; opcionalmente no upstream dftbplus/skprogs).
4. Atualizar o dftb_sk_gen: `third_party/skprogs`, `NOTICE.dftb_sk_gen` e `dftb_sk_gen-changes.patch` (mudanças
   marcadas, licença LGPL mantida), reinstalar (`./install.sh` no dftb_sk_gen) e rodar os testes de lá.

Remotos: `origin` = ac-dias/skprogs, `upstream` = dftbplus/skprogs (a `main` do fork está em 0e4b7bc, 2022-12-21;
o upstream tem ~117 commits a mais, mas o `sktwocnt/lib/gridorbital.f90` e o laço de distâncias são iguais).

## Compilar e testar (sem mexer na instalação do ambiente)
```bash
export PATH=/opt/anaconda3/envs/dftb-sk-gen/bin:$PATH
B=/tmp/skfast   # pasta de build qualquer
FC=gfortran CMAKE_PREFIX_PATH=/opt/anaconda3/envs/dftb-sk-gen cmake -S . -B $B -DCMAKE_BUILD_TYPE=Release
cmake --build $B -j 8
# entrada real: qualquer pasta twocnt.* de um _build do skgen, por exemplo
#   dftb_sk_gen/examples/Si/work_siband_start/_build/si-si/twocnt.g3eq53bg (copiar com cp -rL)
cd <copia da pasta twocnt> && rm -f at1-at2.* && time $B/sktwocnt/prog/sktwocnt < sktwocnt.in > /dev/null
```
O `sktwocnt` lê `./sktwocnt.in` (não stdin) e escreve `at1-at2.ham.dat` e `at1-at2.over.dat` (1ª linha = nº de
linhas; uma linha por distância). Compare com o binário instalado (`/opt/anaconda3/envs/dftb-sk-gen/bin/sktwocnt`)
via numpy (`np.loadtxt(..., skiprows=1)`).

Perfil: compilar com `-DCMAKE_Fortran_FLAGS="-pg" -DCMAKE_EXE_LINKER_FLAGS="-pg"`, rodar, `gprof -b -p <exe> gmon.out`.

## Estado (2026-12-09)
Comparação com o binário da main (0e4b7bc), branch `speedup-sktwocnt`, tabelas iguais até 1e-13 em todos os casos:

| Entrada | Antes | Depois |
|---|---|---|
| Si-Si, potencial, 0,05 bohr, 200x100, 360 dist. | 25,9 s | 6,7 s (3,9x) |
| Ge-Ge, potencial, grade fina 0,02 / 40 / 400x200, 1300 dist. | 378 s | 92 s (4,1x) |
| MoS2 Mo-Mo / Mo-S / S-S, densidade, 0,1 / 20 / 150x75 | ~15 s | ~7 s (2,1–2,3x) |
| Fe-Fe, densidade, 0,1 / 20 / 150x75 | 15,5 s | 7,3 s (2,1x) |

Script de comparação usado: `cmp_twocnt.sh` (no scratchpad da sessão; refaça: copiar cada pasta twocnt duas vezes,
rodar binário velho e novo, comparar com numpy).

Mudanças:
1. `sktwocnt/lib/gridorbital.f90`: `TGridorb2` guarda os coeficientes de Newton do cúbico de cada janela de 4 pontos
   (`newton(4, nGrid)`, em `TGridorb2_init`, reescalados em `rescale`) e avalia por Horner em vez do `polyinter`
   (Neville a cada chamada, 56% do tempo antes). Bug: `rmax` era usado sem valor e `rr > rcut` não retornava.
2. `sktwocnt/lib/twocnt.f90`: harmônicos esféricos Y_lm(θ) calculados uma vez por (l, m) e por átomo em cada
   distância (antes: 2 por integral).
3. `gridorb2_window(rr)` (público em `gridorbital`): a janela de interpolação (que custa um `acos`) só depende de r,
   pois todas as `TGridorb2` usam a mesma grade; `getskintegrals` calcula as janelas em r1 e r2 uma vez e usa
   `getValueWin` para todas as funções radiais, potenciais e densidades. `getValue` = `getValueWin(window(rr), rr)`.

4. `install.sh` (commit bb2d71c): compila e instala em `--prefix` (padrão `~/opt/skprogs/<versão>`, versão =
   `22.1-<branch>-<commit>` via git describe), dependências de um ambiente conda (`--conda-env`, `--create-env`) ou
   do sistema, RPATH p/ as bibliotecas do ambiente, `sktools` copiado p/ o prefixo c/ lançadores (skgen sem
   PYTHONPATH), `skprogs-activate.sh` e módulo `skprogs/<versão>` se houver environment modules (`--modulefiles`,
   padrão `~/modulefiles`). Instalado aqui: `~/opt/skprogs/22.1-speedup-sktwocnt-bb2d71c` + módulo em `~/modulefiles`
   (testado num shell limpo). `taggedfile.py`: np.float/np.int -> float/int.
   O dftb_sk_gen usa esta versão: `third_party/skprogs` sincronizado c/ o branch (sem este CLAUDE.md), NOTICE e
   patch atualizados, recompilado no ambiente `dftb-sk-gen`; a documentação dele orienta a usar este fork.

Na grade de busca o que sobra pesa mais na libXC (potencial XC por ponto) e nas somas de `getHamiltonian`.

## Próximos passos (ideias)
- Calcular o índice da janela (`acos`) uma vez por ponto e avaliar todas as funções radiais daquele ponto
  (hoje cada orbital, derivada, potencial e densidade refaz o `acos` no mesmo r).
- Harmônicos esféricos: pré-calcular por ponto da grade (dependem só do ângulo) em vez de por par de orbitais.
- OpenMP no laço de distâncias de `get_twocenter_integrals` (cada distância é independente); hoje o dftb_sk_gen
  divide a grade em processos (`dftb_sk_gen.twocnt_parallel`).
- Perfilar o `slateratom`.
- Perfilar a grade de busca (150x75) para ver o peso da libXC.

## Port para GPU (avaliado 2026-12-09, descartado 2026-12-11; fora das pendências)
Por que pode valer: cada distância é independente e, dentro dela, ~10^4 pontos de quadratura fazem a mesma conta
(interpolação radial, Y_lm, potencial XC, somas ponderadas) — paralelismo de dados típico de GPU. Por que não agora:
depois das otimizações em CPU o sktwocnt deixou de dominar; o slateratom (solver atômico sequencial) e o DFTB+ não
aceleram em GPU; a libXC tem suporte limitado a GPU; nova dependência para instalar em máquinas e clusters.
Ganho estimado: 5–20x no sktwocnt, bem menos no ajuste inteiro.
Estratégias possíveis, da menos para a mais invasiva:
1. OpenMP offload (`!$omp target teams distribute parallel do`) só no laço de pontos de `getskintegrals`
   (interpolação + Y_lm + somas), mantendo a libXC na CPU: as tabelas `newton`, `rvalues` e as janelas vão para a
   GPU uma vez por par; gfortran/nvfortran/ifx com offload.
2. OpenACC (nvfortran) no mesmo laço: mais simples de anotar, mas preso ao compilador NVIDIA.
3. PBE/LDA reimplementados como função elemental própria (sem libXC) para levar o XC também à GPU; validar contra a
   libXC (mesmos números até ~1e-12).
4. Lote de distâncias na GPU: várias distâncias de um par por chamada (grade gerada na GPU), reduzindo transferências.
5. Núcleo em CUDA/HIP chamado via ISO_C_BINDING: máximo desempenho, maior custo de manutenção.
Antes de qualquer port: OpenMP em CPU no laço de distâncias e perfil do slateratom (passos mais baratos).

**Decisão (2026-12-11): port para GPU descartado; ficamos com CPU (OpenMP/MPI).** Avaliado para as 2x RTX 3060
desta máquina (Ryzen 9 3900X, 12 núcleos). Desvantagens:
- FP64 obrigatório (tabelas iguais até ~1e-12), e a RTX 3060 (placa de jogo) faz FP64 a 1/64 do FP32: ~0,2 TFLOPS
  por placa, contra ~0,7 TFLOPS FP64 de pico do 3900X. O sktwocnt com OpenMP já é ~8x em 12 núcleos: nas 3060 a
  GPU dificilmente ganharia da CPU e poderia perder. Só GPUs de cálculo (A100/H100, FP64 a 1/2) mudariam a conta.
- libXC na CPU: o potencial XC fica fora da GPU (ou PBE/LDA reescritos e validados contra a libXC), com cópias
  CPU<->GPU a cada distância.
- Ferramentas: só o NVHPC 24.11 (módulo `nvhpc/24.11`, nvfortran + CUDA 12) serve; o gfortran 9 do sistema tem
  offload nvptx mas é antigo; o gfortran 15 do conda não tem offload. Mais um compilador e uma dependência para
  instalar em máquinas e clusters, e um segundo caminho de código para manter e testar.
- Ganho no ajuste inteiro (dftb_sk_gen) seria pequeno: slateratom e DFTB+ não vão para a GPU.
Reabrir só se houver acesso a GPUs com FP64 de verdade.

Registro da conversa: o histórico das decisões fica em `dftb_sk_gen/dftb.MD`; anote aqui também o que for
específico deste fork.

## Pendências (dono, 2026-12-09)
1. **Basear o trabalho no original mais recente.** Branch `upstream-sktwocnt-speedup` (a partir de `upstream/main`
   0d5edc7) = `main` atual do dftbplus/skprogs + as otimizações do sktwocnt deste fork, num só commit (interpolação
   de Newton pré-calculada, janela compartilhada, Y_lm em cache; lá `twocnt.f90` virou `twocnt.F90`, conflito só no
   `use`, resolvido mantendo o MPI). Testado contra o original atual: mesmas tabelas (máx. 1e-13), 2,1-4,1x
   (Si 26,9 -> 7,0 s; Ge grade fina 378 -> 92 s; Mo-Mo/Mo-S/Fe ~14 -> ~7 s). O original já tem a correção do NumPy
   (np.float64) e MPI opcional no sktwocnt (`WITH_MPI`, blocos de distância por processo, `common_schedule`).
   PR para dftbplus/skprogs: mais tarde (decisão do dono); ctest do original exige build dentro das fontes
   (ex. `t_build/`). Depois: mover a `main` deste fork para o original atual + install.sh (aceitar `-DWITH_MPI`) +
   README, e atualizar o third_party do dftb_sk_gen.
2. **OpenMP / MPI onde valer a pena** (medir cada um, sempre com tabelas iguais):
   - sktwocnt, laço de pontos de quadratura em `getskintegrals` (interpolação radial, Y_lm, somas): OpenMP
     (`parallel do` com redução), paralelismo dentro de cada distância, complementa o MPI por distâncias do original;
     cuidado com a libXC (chamada sobre o vetor de pontos: dividir por thread ou deixar fora da região paralela).
   - sktwocnt, laço de distâncias/blocos: OpenMP como alternativa ao MPI (mesma máquina, sem mpirun); no dftb_sk_gen
     substituiria o wrapper twocnt_parallel.py. Atenção ao critério de parada por bloco e à ordem da saída.
   - sktwocnt com WITH_MPI: comparar o MPI do original com o wrapper do dftb_sk_gen (mesmos núcleos) e entre nós.
   - slateratom: perfilar primeiro (compressão do Mo ~18 s, átomo livre do Mo ~90 s). Candidatos: montagem das
     matrizes (laços sobre expoentes/primitivas), integrais da base de Slater, XC na grade radial; o SCF é sequencial.
   - skgen (Python): no dftb_sk_gen os pares e compressões já rodam em paralelo; dentro do skgen, rodar
     átomos/compressões independentes em paralelo (multiprocessing).

## Estado (2026-12-10): main = original atual + otimizações + OpenMP
- A `main` do fork agora é o merge do branch `upstream-sktwocnt-speedup` (base `upstream/main` 0d5edc7):
  otimizações seriais do sktwocnt (a2baaad), OpenMP no laço de distâncias (183261b, 163fc9f, 56de197),
  documentação `doc/usage.rst` (5fb8163; agora `doc/manual/usage.rst`). Desenho e plano em `doc/devel/superpowers/`.
- OpenMP: `WITH_OMP` (padrão TRUE), `OMP_NUM_THREADS` threads por processo; cada distância é calculada
  inteira por uma thread → tabelas idênticas para qualquer nº de threads (testado 1..24, 7 entradas reais,
  diferença 0). Com 1 thread roda o laço serial (dentro da região OpenMP o gfortran não embutia
  `getskintegrals`: Fe 136 → 164 s). Ganho em 12 núcleos (0,02 bohr, 400x200): Si/Ge/Mo-S/Mo-Mo ~8x, Fe ~3,7x;
  acima do nº de núcleos físicos não melhora.
- Corrigido (já existia com MPI): `cropData` com blocos aumentados (mais ranks×threads que distâncias por bohr)
  podia dar tabela diferente da serial ou aviso falso de "maximal distance".
- Atenção: o `~/.bashrc` exporta `OMP_NUM_THREADS=1` → 1 thread por padrão.
- O `ctest` deste build: o executor importa `sktools`; com o ambiente `dftb-sk-gen` no PATH ele pega o
  `sktools` antigo instalado no ambiente e falha ao ler os SK-files (IndexError). Configure com o python do
  conda base ou sem o ambiente no PATH.

## Pendências (2026-12-10, revisadas à noite)
Feito em 2026-12-10 (branch `ci-fix`, depois merge na main):
- install.sh: `--mpi` (WITH_MPI, FC=mpifort) e `--no-openmp`; `--jobs` padrão = `nproc --all` (o `nproc` sozinho
  respeita OMP_NUM_THREADS=1).
- MPI × OpenMP testado: ambiente conda temporário (openmpi 5 + gfortran 15 + libxc 6.2.2; os MPI dos módulos
  `openmpi`/`ifort` desta máquina são do gfortran 9 / Intel e não casam com a libxc do conda). 1,2,4 ranks × 1,3,8
  threads nos casos-limite e Si real (4×3, 2×6): tabelas idênticas à serial.
- M1 corrigido: r0 já convergido → 0 linhas também com bloco aumentado.
- CI consertado (falhava também no original): um só `mamba install` num env novo (erro de cache do libmamba ao
  instalar em sequência no base), libxc com `-DCMAKE_POLICY_VERSION_MINIMUM=3.5` (CMake 4), OMP_NUM_THREADS=2.
- Manual em inglês em `doc/manual/`: installation.rst, usage.rst (movido de doc/usage.rst), README.rst e a versão
  PDF (`skprogs-manual.tex` + `installation.tex`/`usage.tex`, gerados do rst com pandoc e ajustados à mão;
  `latexmk -pdf skprogs-manual.tex`). A pasta `docs/` foi juntada em `doc/` (notas de design em `doc/devel/superpowers`).
- dftb_sk_gen: `twocnt_parallel.py` trocado por OMP_NUM_THREADS por par (branch `skprogs-openmp` de lá).

Feito em 2026-12-10 (noite):
- Ambiente `skprogs-mpi` (openmpi 5, gfortran 15, libxc 6.2.2; skprogs com MPI + OpenMP dentro):
  `./install.sh --create-env --mpi --into-env` (libmamba; nome padrão skprogs-mpi com --mpi). Testado num shell limpo:
  2 ranks × 3 threads, Si real idêntico. Um binário MPI sem mpirun gasta ~1,7 s por chamada (OpenMPI 5 sobe o
  prte): o dftb_sk_gen continua com o sktwocnt só OpenMP e instala também `sktwocnt-mpi` (openmpi no
  environment.yml dele).
- slateratom perfilado (Mo, original atual: ~4–5 s por cálculo, bem menos que os 18/90 s da versão antiga):
  `fak` (27% no gprof) e `basis_times_basis*` (normalizações recalculadas em cada ponto). `fak` agora usa tabela
  literal 0..170 (igual bit a bit ao laço, testado −2..175): saídas idênticas, ~8% mais rápido.
- skgen sktable -j N: átomo livre + compressões de todos os elementos em paralelo (ThreadPool; cópia do skdefs por
  tarefa porque os calculadores alteram a configuração (make_spinpolarized); lock no shelve, cujo backend dbm é
  importado na 1ª abertura; makedirs exist_ok). Mo-S do zero 104 -> 66 s, SK-files idênticos. Teste
  `GGA-PBE96/Non-Relativistic-jobs` (sem o deepcopy falha ~1 em 3). dftb_sk_gen passa -j = núcleos por par (se o
  skgen aceitar --jobs).

Teste do job MPI do CI (2026-12-10, fim do dia):
- A falha única do job mpich + libxc 7 (TEST_MPI_PROCS=2) em e73ce61 derrubou os 11 testes em ~2 s cada: problema do
  runner naquela execução, não do código. Estresse no GitHub: o job repetido 8 vezes em paralelo, 8/8 verdes.
- CI agora mostra a saída do sktwocnt (twocnt.*/output) quando um teste falha (antes ficava escondida pelo skgen).
- Reprodução local (env conda mpich 5.0.2 + libxc 7.0.0 + compiladores conda-forge, build Debug, -DTEST_MPI_PROCS=2,
  ctest -j1): 1ª rodada interrompida no teste 9/12, todos aprovados até ali. Faltou repetir ~10 vezes (cada rodada
  ~5 min em Debug). Para retomar: conda create -p <env> -c conda-forge c-compiler cxx-compiler fortran-compiler
  openblas libopenblas cmake fypp numpy scipy python=3.12 libxc=7.0.0 mpich mpich-mpifort; build dentro das fontes
  (ex. t_build_mpich) com FC/CC do env; loop de ctest -j1.

Feito em 2026-12-11 (branch `pending-fixes`, depois merge na main):
- Causa da falha do job MPI do CI (voltou em 62f77e4): o mpich do conda-forge usa UCX, que em alguns runners tenta
  a placa Azure `mana_0` (ud_verbs) e aborta no MPI_Init ("Address not valid"); depende da máquina sorteada, daí
  o vaivém. Conserto: `UCX_TLS: self,sm` no env do workflow (testes numa máquina só). Repetido 8x no CI:
  8/8 verdes (como antes do conserto também; o que garante é o UCX não abrir mais o ud_verbs).
- ctest: `TEST_OMP_THREADS` (config.cmake, padrão 2) vira `OMP_NUM_THREADS` de cada teste (propriedade
  ENVIRONMENT em test/prog/sktable/CMakeLists.txt); não depende mais do shell.
- slateratom: `basis_norm(alpha, m)` + núcleos `*_nrm` de `basis_times_basis`, `_1st`, `_2nd`,
  `basis_1st_times_basis_1st`; `density_at_point*` monta a tabela `nrm(poly, alpha)` uma vez por camada
  (antes: 2 normalizações com potência, sqrt e fak por par e por ponto). Saídas idênticas bit a bit (todos os
  arquivos de Mo átomo, Mo compressão, Fe átomo); Mo 4,5 -> 3,2 s, Fe 6,3 -> 4,3 s (1,4x). Entradas de perfil:
  pastas atom0/comp.* antigas do dftb_sk_gen convertidas p/ o formato novo (scftol na 1ª linha, "1 # Compression
  ID" por l, mixer "2 0.1").
- Atenção ao comparar o slateratom: build com MKL (o cmake acha a do conda base se o env não estiver no PATH) e
  com OpenBLAS (o do env dftb-sk-gen, usado pelo install) diferem ~1e-6 desde a 2ª iteração do SCF. Compare
  sempre com a mesma BLAS (-DBLAS_LIBRARY/-DLAPACK_LIBRARY=$E/lib/libblas.so). Com OpenBLAS: código antigo x
  instalado (novo) idênticos bit a bit; Mo 4,45 -> 3,01 s, Mo compressão 3,44 -> 2,46 s, Fe 5,88 -> 4,07 s.
  dftb_sk_gen sincronizado (d16abb9), 83 testes ok.
- Manual: linha TOOLCHAIN da tabela (estava fundida com CMAKE_BUILD_TYPE), rótulos de seção prefixados por
  capítulo no rst2tex.py (havia dois `testing`). Com latexmk, refs `ch:` aparecem indefinidas por estado velho:
  compilar numa pasta limpa (2x pdflatex) para conferir.

Em aberto: só o item 2 (PR upstream, decisão do dono, fica para depois); itens 1 e 3 feitos em 2026-12-11; GPU descartada:
1. Feito em 2026-12-11 (e850b19, na main; dftb_sk_gen sincronizado, README e manual com os tempos novos):
   exp(-(alpha+beta)r) uma vez por par de expoentes (argumento `ex` dos núcleos `*_nrm`; nos
   `density_at_point*` e na matriz XC, tabela por par em `build_dft_exc_matrix`), normalizações uma vez por
   elemento da matriz XC (`basis_times_basis_times_r2_nrm`), uma tabela `cc` por quádrupla de expoentes no
   `coulomb`. Os bits não mudam (as mesmas contas, só reaproveitadas); saídas idênticas, ctest 12/12.
   OpenBLAS: Mo 3,1 -> 2,1 s, Mo compressão 2,5 -> 1,7 s, Fe 4,1 -> 2,7 s (~1,5x).
   O gprof atribui os núcleos de density.f90 ao `coulomb` (símbolo errado) e não mostra o libm: use perf
   ou tempo total.
   Também feito (2026-12-11, branch `slateratom-powers`): potências rr**k uma vez por ponto (`rr_powers`,
   argumento `pw(-2:)` dos núcleos; negativas só p/ rr /= 0, pois o output.f90 chama a densidade em r = 0 e
   o Debug usa -ffpe-trap=zero) e uma tabela `cc` por beta e quádrupla no `hfex`/`hfex_lr` (`cc()` removida).
   Idêntico bit a bit (Mo, Mo compr., Fe, Mo PBE0/LCY/CAMY, Mo ZORA; Debug com -fcheck=all sem erro; ctest
   12/12). Mo 2,2 -> 1,2 s, compr. 1,8 -> 1,05 s, Fe 2,95 -> 1,55 s, PBE0 2,5 -> 1,3 s, LCY 3,4 -> 2,0 s,
   CAMY 3,6 -> 2,1 s. Entradas híbridas/ZORA: mo_atom com a linha do funcional trocada (7 + "0.25", 5 + "0.3",
   9 + "0.3 0.2 0.46") e "2000 194 11 1.0" (Becke); ZORA = .true. na 1ª linha.
   ZORA feito (2026-12-11, branch `slateratom-zora`, 02ec850): `exp_int_all` (todas as potências de uma
   recursão) no `cou_pot`, `exp_int(r=0)` 1x por par, `zora_t_correction` c/ normalizações 1x por elemento,
   exp por par de expoentes e potências de r por ponto (`basis_1st_times_basis_1st_times_r2_nrm`): Mo ZORA
   5,0 -> 1,9 s, idêntico bit a bit (+ Debug -fcheck=all, ctest 12/12).
2. PR para dftbplus/skprogs: quando o dono decidir (branch `upstream-sktwocnt-speedup`; o conserto do CI, o M1,
   o TEST_OMP_THREADS e as normalizações do slateratom também serviriam lá).
3. Feito em 2026-12-11 (branch `nvfortran`, 60ade5b): nvfortran 24.11 (módulo `nvhpc-nompi/24.11`) tinha erro
   interno do compilador no `!$omp parallel do ... firstprivate(beckeInt)` (também com `private` do tipo
   derivado); agora `beckeIntThreads(nThreads)` compartilhado e indexado por `omp_get_thread_num()+1`. Tabelas:
   gfortran idêntico à instalada (0) com 1/4/12 threads, MPI x OpenMP 2x3/1x12/4x2 idênticos, Debug ok;
   nvfortran = gfortran até 1e-12 (LCY; 1e-13 nos semi-locais) e idêntico a si mesmo entre 1/4/12 threads;
   o beckeInt só é usado nos funcionais LC/CAM: testado com twocnt de LCY-BNL, CAMY-PBEh, CAMY-B3LYP
   (copiadas do ctest, passo 0,05 -> 10 linhas): novo x instalado (firstprivate) = 0 com 1/4/12 threads e
   MPI x OpenMP 2x3/4x2; ctest 12/12 e slateratom
   (energias iguais) com nvfortran; tempo igual ao gfortran (Si 1,4 s c/ 12 threads). Receita: libXC 6.2.2
   com CC=nvc FC=nvfortran (-DENABLE_FORTRAN=ON -DBUILD_TESTING=OFF), cmake com BLAS/LAPACK do NVHPC
   (compilers/lib), build DENTRO das fontes p/ o ctest (t_build_nv: apagar depois, não está no .gitignore).
   Testado depois (2026-12-11): nvfortran + MPI (módulo `nvhpc/24.11`, não `nompi`; FC=mpifort -DWITH_MPI=ON,
   MpiFx baixado pelo cmake; UCX_TLS=self,sm): ctest 12/12 c/ TEST_MPI_PROCS=2 e tabelas idênticas em 2x3,
   1x12, 4x2. ifx 2022.2 local (`source /opt/intel/oneapi/setvars.sh`; o módulo `ifort` não põe o ifx no PATH;
   libXC 6.2.2 c/ CC=icx FC=ifx; BLAS = MKL do conda base): ctest 12/12, tabelas idênticas entre 1/4/12 threads
   (semi-locais e LCY/CAMY), = gfortran até 1e-12, slateratom c/ energias iguais. Os builds in-source
   t_build_ifx e t_build_nvmpi (não estão no .gitignore) foram deixados p/ o dono apagar. Nada mais pendente aqui.
