# Etapa 6 — retenção do Marco B (GOV-RET-01) e encerramento (30/11/2026)

**Estado operacional: ENCERRADA — RETENÇÃO VALIDADA.**

**Natureza:** só documentação no repositório. Código, testes, dependências, workflows, CHANGELOG, tags e `main` não
mudaram. No servidor de processamento, a cópia e as exclusões foram feitas exclusivamente pelos manifestos aprovados.

**Base:** `develop` em `cbfd5aa` (PR #99). A versão 2.1.0 (tag `v2.1.0`, 29/11/2026) abriu o Marco B
([registro do lançamento](2026-11-29-stage-6-release-2.1.0.md); [GOV-RET-01](../../retention-policy.md), §2; D-013).

## Resumo em linguagem simples

O lançamento da 2.1.0 abriu a revisão dos dados guardados "até o Marco B": D-Bench, etapa 4, LZV e etapa 3. O
servidor foi lido primeiro, sem nenhuma alteração, e os manifestos foram montados a partir dessa leitura. O
responsável aprovou o "pacote recomendado", que tinha três partes:

- **Segunda cópia da DestinE v2:** os dados que tinham uma só cópia ganharam outra num disco diferente do mesmo servidor.
- **Descarte do re-adquirível:** saíram os NetCDF NCAR montados e as partes brutas da D-Bench, nas duas cópias.
- **Etapas 4 e LZV:** a etapa 4 ficou reduzida ao caso 19790205, e o espelho ARCO da LZV foi descartado.

**Foram apagados 152,89 GB (142,39 GiB)**, com conferência de tamanho e sha256 de cada arquivo imediatamente antes da
exclusão. Não houve nenhuma falha, e a conferência posterior não achou nenhuma perda. Os resultados negativos, as
referências CDS, a memória das campanhas e o caso de regressão 19790205 ficam.

## 1. Leitura do servidor (30/11/2026, somente leitura)

- **Tamanhos e manifestos:** conferiram com os registros anteriores (pastas da etapa 4, etapa 3, LZV e D-Bench).
- **Conferência dos índices de sha256:** os primeiros "ausente/FAILED" vinham da pasta de onde os caminhos eram
  lidos. Rodada a partir da raiz de cada pasta, a conferência deu:
  - **Etapa 3:** 1 363 OK. Os 130 ausentes são exatamente os apagados em 27/11 (31 recortes, 13 brutos, 86 entradas
    de `runs/`), [registro de 27/11](2026-11-27-stage-3-retention.md);
  - **LZV:** 85 OK e 1 FAILED, em `logs/deviations.log`. É a divergência já registrada: a 6.ª linha foi acrescentada
    em 02/11 ([registro de 06/11](2026-11-06-lzv-closure-retention.md)).
- **Ambiente `lorenz-4d`:** uma só revisão (25/11/2026), igual ao conjunto da D-043 (zarr 3.4.2, numcodecs 0.17.1,
  xarray 2026.9.0, fsspec 2026.9.0, dask 2026.8.0).
- **Clone do repositório no servidor:** `develop` em `c0e3942`. O arquivo não rastreado `inputs/namelist_WRF_bigua`
  (297 B) não é igual a nenhum `inputs/namelist*` do repositório nem a nenhum arquivo de `inputs/` na história do
  clone. É configuração de outra análise do responsável e **não pertence ao LECTK**. A pendência da etapa 4
  ([registro de 25/11](2026-11-25-stage-4-retention.md), §8) fica **encerrada sem ação**.
- **Local da D-Bench**, que faltava no [registro de 01/11](2026-11-01-dbench-retention-cleanup.md) (correção por
  nota; aquele registro não foi alterado):
  - área principal em `[área de dados do servidor]/dbench_private`, com o diagnóstico pós-encerramento e a auditoria ao lado;
  - cópia de preservação na área de usuário em `[área de preservação no segundo disco]`, que é **outro dispositivo do mesmo servidor**.
- **Dispositivos:** `[área de preservação no segundo disco]` e `[volume de dados do servidor]` são sistemas de arquivos distintos. Havia ≈ 1,1 TB livres em `[área de preservação no segundo disco]`.

## 2. Decisões aprovadas ("pacote recomendado", 30/11/2026; D-056)

| Conjunto | Decisão |
|---|---|
| D-Bench | **Nas duas cópias**, descartar os NetCDF NCAR montados (Get a Subset, kerchunk e NCSS da Etapa B; minibench da Etapa A) e as partes brutas Get a Subset C2 e C4. Ficam as referências CDS, protocolos, registros, código congelado, resultados negativos, diagnóstico pós-encerramento e auditoria |
| D-Bench, 35 itens INVESTIGAR por cópia (0,95 GiB) | Passam a **ARQUIVAR** como resultados negativos: 15 partes brutas do diagnóstico Get a Subset de 30/10, o NetCDF montado desse diagnóstico, 9 partes NCSS de 19800318 nunca montadas e 10 arquivos pequenos de metadados |
| DestinE v2 (12 arquivos, 4,85 GB) | Ganha **segunda cópia em `[área de preservação no segundo disco]`**. As originais ficam, inclusive os 9 `common_destine_*` que o manifesto marcou como CONDICIONAL |
| Etapa 4 | Reduzida ao **caso 19790205 em todas as rotas** (15 entradas) e às 5 referências kerchunk lidas pela regressão da 4a1. Saem 43 entradas de outros casos e as 10 referências kerchunk da 2b; 5 delas eram idênticas, por sha256, às da 4a1 |
| LZV | Descartar o espelho ARCO A1 (1 788 objetos): recuperável da fonte pública e com sha256 por objeto no inventário v2 selado |
| Etapa 3 | Tudo fica (15,2 MB) |
| Links simbólicos | Remover só os que apontam para arquivo descartado. A lista exata foi gravada antes da execução |

O ambiente `lorenz` continua fora da lista de retenção do projeto.

## 3. Execução (30/11/2026, 13:33–13:40 UTC)

**Executor**, para cada arquivo, imediatamente antes de apagar:

- conferiu o sha256 dos 6 manifestos no início de cada fase;
- conferiu que nenhum componente do caminho é link, que o arquivo é regular com `nlink` = 1 e que tamanho e sha256
  batem com o manifesto;
- usou só `unlink`, nunca remoção recursiva;
- parava na primeira falha.

As fases correram em sequência e só seguiam se a anterior terminasse sem falha.

| Fase | Itens | Bytes | Falhas |
|---|---:|---:|---:|
| Cópia da DestinE v2 para a área de preservação em `[área de preservação no segundo disco]` | 12 | 4 851 108 451 | 0 |
| LZV: espelho ARCO A1 | 1 788 | 2 711 925 619 | 0 |
| Etapa 4: entradas e referências | 53 | 7 716 090 769 | 0 |
| Links pendurados da etapa 4 (entradas da fase 2) | 43 | — | 0 |
| D-Bench, cópia principal | 396 | 71 233 006 958 | 0 |
| D-Bench, cópia de preservação | 396 | 71 233 006 958 | 0 |
| Links pendurados da D-Bench (22 internos e 7 do diagnóstico pós-encerramento) | 29 | — | 0 |
| **Total apagado** | **2 633 arquivos e 72 links** | **152 894 120 304** | **0** |

- **Cópia da DestinE v2:**
  1. conferir o sha256 da origem;
  2. copiar com nome temporário e conferir o sha256 da cópia;
  3. renomear para o nome final;
  4. abrir com xarray e ler uma variável inteira, igual à origem em 12/12;
  5. deixar a cópia somente leitura;
  6. conferir o `SHA256SUMS` no destino: 12/12 OK.
- **Diretórios:** 60 ficaram vazios e foram removidos, todos dentro das árvores tratadas: 11 no espelho LZV, 27 nas
  pastas da 2b e 11 em cada cópia da D-Bench. Nenhuma permissão precisou ser alterada.
- **Não apagados, como aprovado:** os 9 CONDICIONAL da etapa 4 e os 35 itens por cópia que eram INVESTIGAR.

## 4. Conferência posterior (somente leitura)

- **Apagados:** 0 dos 2 633 arquivos e 72 links continuam presentes.
- **Retidos:** os 5 721 arquivos dos retidos, dos antigos INVESTIGAR e dos CONDICIONAL estão presentes, com o mesmo
  tamanho.
- **DestinE v2:** 24 de 24 sha256 corretos (12 originais e 12 cópias).
- **Etapa 3 e LZV:** os índices dão o mesmo resultado de antes (1 363 OK com os 130 já apagados; 85 OK com o
  `deviations.log`).
- **Links:** nenhum link quebrado nas árvores tratadas.

## 5. Espaço recuperado

| Pasta (`du -sb`, tamanho aparente) | Antes (B) | Depois (B) | Diferença (B) |
|---|---:|---:|---:|
| D-Bench, cópia principal | 84 269 249 925 | 13 036 240 563 | −71 233 009 362 |
| `lectk_bench2b_20261109` | 8 066 218 553 | 3 745 618 792 | −4 320 599 761 |
| `lectk_bench2b_round2_20261113` | 4 825 795 756 | 1 430 304 748 | −3 395 491 008 |
| `lectk_zarr_vertical_20261102` (LZV) | 3 908 720 483 | 1 196 794 864 | −2 711 925 619 |
| `lectk_bench2b_phase2_20261119` (links) | 14 864 322 | 14 859 508 | −4 814 |
| Diagnóstico pós-encerramento da D-Bench (links) | 40 560 046 | 40 559 297 | −749 |
| D-Bench, cópia de preservação | 84 406 599 327 | 13 173 592 369 | −71 233 006 958 |
| Nova área de preservação do Marco B (cópia da DestinE v2 e registro) | 2 403 183 | 4 854 123 906 | +4 851 720 723 |
| Demais pastas da etapa 4 e etapa 3 | — | — | 0 |

**Por dispositivo** (`df`, espaço usado):

- **`[área de preservação no segundo disco]`:** −66 382 127 104 B (**61,82 GiB líquidos**, já descontada a nova cópia). O uso caiu de 16 % para 11 %.
- **`[volume de dados do servidor]`:** −76,05 GiB pela soma do `du` das pastas (81 661 031 313 B) e −81 089 081 344 B pelo `df`. A
  diferença vem da atividade de outros usuários no sistema de arquivos compartilhado.

## 6. Consequências aceitas na aprovação

1. **Execuções sem dados locais:** as que dependiam dos links removidos não podem ser refeitas sem nova aquisição. Os
   CSV e as saídas do LEC ficam.
2. **Híbridos C1/C3:** a recriabilidade dos híbridos do diagnóstico pós-encerramento
   ([registro de 01/11](2026-11-01-dbench-retention-cleanup.md)) não pode mais ser demonstrada, porque os NetCDF kerchunk
   montados saíram. A conclusão aprovada continua documentada.
3. **Regressão da etapa 4:** fica reduzida ao caso 19790205. Refazer as outras comparações exige baixar de novo, e a
   igualdade de bytes não é garantida.
4. **Referências kerchunk da 2b de 1980–1989:** as cinco não existem mais. São recriáveis com o kerchunk, mas com
   outros bytes.

## 7. Estado final de cada conjunto

| Conjunto | O que fica | Onde |
|---|---|---|
| D-Bench | 9 NetCDF CDS de referência; protocolos, registros e ledgers; código congelado; resultados negativos (piloto NCAR da tentativa b, recovery1, diagnóstico de tamanho NCSS e os 35 antigos INVESTIGAR); diagnóstico pós-encerramento e auditoria. ≈ 13,0 GB por cópia | duas cópias, em `[volume de dados do servidor]` e em `[área de preservação no segundo disco]` |
| Etapa 4 | Caso 19790205 em todas as rotas (15 entradas), 5 referências kerchunk da 4a1, harness, scripts, R-DIAG, R-EXTRATO e R-EVIDENCIA | `[volume de dados do servidor]` |
| DestinE v2 | Os 12 arquivos | duas cópias: originais em `[volume de dados do servidor]`; cópia somente leitura com `SHA256SUMS` em `[área de preservação no segundo disco]` |
| LZV | Toda a memória e os NetCDF A1, A3 e NCAR | `[volume de dados do servidor]` |
| Etapa 3 | Tudo (15,2 MB) | `[volume de dados do servidor]` |

**Próximo marco de revisão dos retidos (D-057):** a próxima versão estável ou 30/11/2027, o que vier primeiro. Como no
Marco B, o marco é gatilho de revisão, não autorização de exclusão.

## 8. Evidência fora do Git

**Registro durável:** pasta `execucao/` da nova área de preservação do Marco B, na área de usuário do servidor. Contém
os manifestos usados, o log por arquivo, a lista de links, as permissões alteradas (nenhuma), os diretórios removidos,
`du` e `df` antes e depois, a conferência posterior e os scripts.

| Arquivo do registro | sha256 |
|---|---|
| `exec_log.tsv` | `0b469a732cb7bc8729ed27fa65995c32ab33ee352ae5af3001be58a4a4dbfb56` |
| `links_a_remover.tsv` | `035738e6988a1ea3799ad5ef3f2fa5954c63c6dd43a7377aef3235db792ef5ff` |
| `rmdirs.tsv` | `20b54ecb341990680c77eeb13d94c3a4edba92d0a60b2b42105fed34c863fbbe` |
| `conferencia_posterior.json` | `d797cdaacfb1bb8ab577bb8e954034648442555b9b83bc3859489c6a5e8b022e` |
| `scripts/exec_marcoB.py` | `514132f64926d9596d06b745440dc63504d42d73b1fa2d66fd4f7fb7458b74d0` |
| `scripts/verify_marcoB.py` | `bfc9e8f0122893d79f81fde7e5ec594cba42f76669556a40de6925771bc639f7` |

| Manifesto | sha256 |
|---|---|
| `MANIFESTO_COPIA_destine_v2.tsv` | `f477027cc5e87d05f62c69eb011de917bd9d9d54444fdc1a4c9473958736ad19` |
| `MANIFESTO_DESCARTE_dbench.tsv` | `78b5f8fc8a848354b36ecbeaa1b735e3f7ec13046900832e3f2b1dfe7ff75acf` |
| `MANIFESTO_DESCARTE_lzv.tsv` | `02130ccb7c838d9f93e10b7451d7b78289b0542ab78bb407c5f0ae9343e62713` |
| `MANIFESTO_DESCARTE_stage4.tsv` | `15be8fcba8248482d9f105a58f689d3d4ccaa392be5e978a6b7cc8db10ddf4f0` |
| `LISTA_FICA.tsv` | `2412a1791b9aac11a23c106c48f97abe44b2ccb46105b3bb359572b3880fc2b4` |
| `INVESTIGAR.tsv` | `6e17969660e2dd6f23dcd7b436612b5ba159b3e5b74490a681ab9b75d55fb2bf` |

O resumo de transferência fica fora do repositório (D-044).

Aprovado pelo responsável, PR #100.

> Nota de 30/11/2026: caminhos substituídos por rótulos em 30/11/2026; histórico no Git.
