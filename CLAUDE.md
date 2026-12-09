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
Entrada de teste: Si-Si, passo 0,05 bohr, 200x100 pontos, 360 distâncias.

| Versão | Tempo | Diferença |
|---|---|---|
| main (0e4b7bc) | 25,9 s | referência |
| speedup-sktwocnt, passo 1 | 12,3 s (2,1x) | ham ≤ 1e-17, over idêntico |

Passo 1 (feito, não commitado ainda no momento desta nota — ver `git log`): `sktwocnt/lib/gridorbital.f90`
- `TGridorb2` guarda os coeficientes de Newton do polinômio cúbico de cada janela de 4 pontos (`newton(4, nGrid)`,
  calculados em `TGridorb2_init`, reescalados em `rescale`); `getValue` avalia por Horner em vez de chamar o
  `polyinter` (Neville, refazia a interpolação a cada chamada: 56% do tempo antes).
- Bug corrigido: `TGridorb2_getValue` usava `rmax` sem inicializar e não retornava para `rr > rcut`
  (agora `rmax = rcut` e `return`; na prática não muda resultados, pois `rvalues(nGrid)` é enorme).

Perfil depois do passo 1: interpolação (`getValue`) ~47%, `get_twocenter_integrals` ~26%, harmônicos esféricos
(`trealtessy_getvalue_1d`) ~20%, geração da grade ~4%.

## Próximos passos (ideias)
- Calcular o índice da janela (`acos`) uma vez por ponto e avaliar todas as funções radiais daquele ponto
  (hoje cada orbital, derivada, potencial e densidade refaz o `acos` no mesmo r).
- Harmônicos esféricos: pré-calcular por ponto da grade (dependem só do ângulo) em vez de por par de orbitais.
- OpenMP no laço de distâncias de `get_twocenter_integrals` (cada distância é independente); hoje o dftb_sk_gen
  divide a grade em processos (`dftb_sk_gen.twocnt_parallel`).
- Perfilar o `slateratom`.
- GPU: avaliada como opção; ver a resposta registrada no `dftb.MD` do dftb_sk_gen.

Registro da conversa: o histórico das decisões fica em `dftb_sk_gen/dftb.MD`; anote aqui também o que for
específico deste fork.
