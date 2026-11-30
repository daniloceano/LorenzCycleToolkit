# Etapa 5 — arrumação final (28/11/2026)

**Estado operacional: CONCLUÍDA (PR #95).**

**Natureza:** correções de código e de testes, documentação e limpeza de branches remotas. Nenhum valor de saída do
LEC mudou; nenhum pedido às fontes mudou. `main`, tags e releases ficam inalterados.

**Base:** `develop` em `fc97088` (PR #94). Branch única da etapa (D-042): `chore/stage-5-cleanup-2026-11-27`.

## Resumo em linguagem simples

A etapa fechou as pendências de arrumação da D-019 e os itens abertos do backlog. O `--wekeo` passou a ler por
inteiro cada arquivo baixado, apagando e baixando de novo (o mesmo pedido) o que vier incompleto, como o HDF5
truncado da etapa 3. O `--cdsapi` só deixa o arquivo final no destino quando ele está completo. Domínios inválidos
(valores do `box_limits`, latitudes invertidas, caixa com menos de 2 pontos de grade) agora dão mensagens claras em vez
de erros internos. Os textos antigos sobre os níveis verticais foram trocados pela medição de dez casos. Duas branches
antigas foram excluídas do remoto, com cópia em bundle.

## 1. Itens da etapa

| Item | Estado | Commit | Evidência |
|---|---|---|---|
| P0 — §7 do registro de retenção da etapa 3 | feito | `a67706d` | uma linha: "Aprovado pelo responsável, PR #94." |
| P1 — integridade do arquivo baixado pelo `--wekeo` | feito | `4064f54` | §2 |
| P2.4 — `--cdsapi`: arquivo final por nome temporário | feito | `7876b23` (teste do ncar: `7da37d0`) | §3 |
| P2.1 — `test_packaging`: versão dos metadados | feito | `86b9514` | §4 |
| P2.2 — `drop` → `drop_vars` (`expver`, `number`) | feito | `57161ae` | §4 |
| P2.3 — mensagem das referências do kerchunk | feito | `c96657b` | §4 |
| P4 — mensagens de domínio inválido | feito | `1bb6d90` | §5 |
| P5 — documentação e CHANGELOG | feito | `6313896` | §6 |

## 2. P1 — `--wekeo`

**Lacunas encontradas no código:** (a) sem `Content-Length`, arquivo truncado era aceito e gravado no registro como
"downloaded"; (b) na nova execução, a parte era reaproveitada porque só o sha256 era conferido; (c) o erro, quando
surgia, era a mensagem crua do HDF5; (d) `<arquivo>.wekeo-tmp.nc` podia ficar se a montagem falhasse.

**Correção:** cada membro NetCDF é aberto com netCDF4 e as cinco variáveis são lidas fatia a fatia no tempo, após cada
download e ao reaproveitar uma parte do registro. Arquivo ilegível é apagado, não é marcado como baixado e o mesmo
pedido é baixado de novo dentro das duas tentativas existentes (nunca novo pedido); esgotadas, o erro traz mês, id do
pedido e bytes recebidos. A montagem remove o temporário em qualquer falha. A proveniência registra, por mês, se houve
`Content-Length` e o resultado das conferências.

**Testes** (`tests/test_wekeo_hda.py`, simulados, sem rede; 8 funções novas): antes, 7 falharam (a cru `OSError: NetCDF:
HDF error` nas truncadas sem `Content-Length`, parte registrada reaproveitada, temporário deixado, campos de
proveniência e funções ausentes); o oitavo, resposta truncada **com** `Content-Length`, já passava (não havia lacuna).
Depois: 28 de 28 no arquivo.

**Diagnóstico das demais rotas** (leitura do código; ARCO e DestinE não foram executadas):

| Rota | Truncamento detectado? | Arquivo final atômico? |
|---|---|---|
| `--cdsapi` | Sim, pelo cliente: cdsapi 0.7.0 compara os bytes com o `contentLength` do job (`api.py` 171–190); cdsapi 0.7.6 com ecmwf-datastores-client 0.2.0 usa `Results._check_size` contra `asset["file:size"]` (`processing.py` 610–614, 658). O LECTK não relê o conteúdo. | Não: o cliente grava direto no alvo; o final saía por `to_netcdf` direto (corrigido em P2.4) |
| `--ncar` NCSS | Sim: `Content-Length` quando existe; sem ele, `check_piece` lê todos os valores e exige que sejam finitos (`ncar_gdex.py` 1165, 1266); partes guardadas relidas (1184–1195) | Sim: `.part`, `check_output`, `os.replace` (1707–1775) |
| `--ncar` Get a Subset | Parcial: tamanho listado e assinatura (`gdex_sources.py` 1040); sem tamanho listado, a leitura em `fetch` (1092) falha com erro cru, sem nova tentativa | Sim: `.part` e `os.replace` (1044); peça por `check_piece` |
| `--ncar` kerchunk | Sim: cada faixa de bytes contra o tamanho esperado e decodificação zlib; depois `check_piece` | Sim; referências JSON por `.part` e `os.replace` (505–512) |
| `--arco` | Sem conferência de tamanho no LECTK; `check_output` relê tudo e exige valores finitos (`arco_zarr.py` 625–648); chunk ausente é erro | Sim: `.arco-tmp.nc` e `os.replace` (622); destino removido se a checagem falhar |
| `--destine` | Igual ao ARCO (`destine_edh.py` 615–636) | Sim: `.destine-tmp.nc` e `os.replace` (612) |

## 3. P2.4 — `--cdsapi`

`src/utils/tools.py` grava `<infile>.cdsapi-tmp.nc` e faz `os.replace`, removendo o temporário em qualquer falha. O
reaproveitamento de arquivo existente e os valores não mudaram. Teste novo
(`test_failure_while_writing_leaves_no_destination_or_temporary`): falha sem a correção, passa com ela. Efeito
colateral: 11 testes de `tests/test_cdsapi.py` e o de `tests/test_ncar_gdex.py` simulavam `to_netcdf` sem criar
arquivo; os stubs passaram a criá-lo (o de `test_cdsapi.py` em `7876b23`, o de `test_ncar_gdex.py` em `7da37d0`).

## 4. P2.1–P2.3

- **P2.1:** o `egg-info` antigo (v1.1.3, ignorado pelo Git) na raiz era achado antes de qualquer instalação; de fora da
  raiz o env `lorenz` tinha a 1.1.1. O teste compara primeiro a versão com a do `pyproject.toml` e falha dizendo de onde
  leu os metadados e como reinstalar. `pip install -e .` **não** corrige o `egg-info` da raiz (testado em cópia, com
  setuptools 69.5.1); o responsável o renomeou.
- **P2.2:** `drop_vars` não emite aviso; no xarray 2024.2.0 o aviso era `DeprecationWarning`. Resultados iguais.
- **P2.3:** quando as tentativas se esgotam, a mensagem diz quantas referências ficaram guardadas e que basta rodar de
  novo. Número de tentativas, espera e retomada parcial **não** mudaram. Teste novo falha antes, passa depois.

## 5. P4 — domínio inválido

**Causa de F1:** o corte (`slice_domain`, na preparação) roda antes do framework fixo, que era onde a checagem das
latitudes estava; a checagem foi movida para `read_box_limits`, sem duplicar a lógica. Valores do `box_limits` devem ser
numéricos e não vazios (erro nomeia chave, valor e arquivo). `require_grid_points` exige ao menos 2 pontos de grade em
latitude e longitude da caixa (fixa, em `slice_domain`; de cada horário no `--track`, em `lec_moving`) e informa a caixa
pedida, a área dos dados e o passo da grade. Saída 1 com traceback mantida.

**Testes:** `tests/test_domain_messages.py`, 15 testes: 11 de caso corrigido falhavam antes; 4 de guarda (F4a, F4b, F5c,
T4) passam antes e depois. Um teste existente mudou de expectativa: `test_cli_track_failure_keeps_timing` — um `--track`
fora dos dados agora falha na fase de preparação, não na do LEC; o tempo continua guardado.

**Matriz** (dados `samples/testdata_ERA5.nc`, lat −45..−15, lon −65..−25, 0,25°):

| Caso | Antes | Depois |
|---|---|---|
| F1 `min_lat > max_lat` | "empty subset" | mensagem de latitudes invertidas, antes do corte |
| F2 `min_lon > max_lon` | claro | igual |
| F3a/F3b caixa toda fora | `IndexError` | menos de 2 pontos, "does not overlap the data" |
| F4a/F4b parcialmente fora | saída 0, corte com aviso | igual |
| F5a/F5b menos de 2 pontos | `IndexError` | menos de 2 pontos |
| F5c exatamente 2 pontos | saída 0 | igual |
| F6a valor não numérico | `could not convert string to float` | chave, valor e arquivo |
| F6b chave ausente | claro | igual |
| F6c valor vazio | usou outro valor ou "empty subset" | "min_lat is empty" |
| T1/T2 posições fora | `distances must match…` | menos de 2 pontos, "does not overlap" |
| T3 uma posição | claro | igual |
| T4 caixa maior que os dados | saída 0, aviso | igual |

## 6. P5 — documentação

`remote_data_acquisition.rst`, seção 3.2: níveis de cada rota e medição de dez casos (32 → 13 níveis, caixa fixa), com o
experimento de um caso como subseção; frases de integridade (`--wekeo`), de referências (kerchunk) e de arquivo final
(`--cdsapi`); avisos e limitações do ARCO e `troubleshooting.rst` ("Do I need all 37 levels?") atualizados;
`era5_products_vertical_levels.rst` e `remote_data_acquisition_case_details.rst` ajustados; CHANGELOG com a seção da
etapa 5. Sphinx 8.2.3 com `-W -E` sem avisos.

## 7. Suíte completa

Com `CARTOPY_DATA_DIR=~/.local/share/cartopy` (cache local do Natural Earth, sem download), no Mac, env `lorenz`:
**776 passam, 42 pulados, 0 falhas** em 12 min 35 s (saída 0), no commit `6313896`. Os 42 pulados são os testes de ARCO e
DestinE (zarr ausente no Mac). Execuções anteriores da etapa: P1 — 758 passam, 1 falha preexistente
(`test_packaging`, metadados antigos); P2 — 9 falhas por regressão do P2.4 em `test_ncar_gdex.py` (corrigidas) e a do
`test_packaging` (de propósito, até renomear o `egg-info`); P4 — 775 passam e 1 falha, corrigida (§5).

## 8. Branches remotas

- **Excluídas pelo responsável em 27/11/2026:** `cressman-filter` (`bea4ee3`) e `global-deviations` (`1dfd64c`), com
  cópia em `[pasta de arquivos do Mac]/branches_apagadas_2026-11-27.bundle` (SHA-256
  `f864df5461eeceafae7c0a27de19225151d018f1a44720d46c3dcac9e978053f`, 97 943 034 bytes; `git bundle verify` ok). Para
  restaurar (**nota de 30/11/2026:** o responsável decidiu descartar esta cópia nessa data; o comando fica só como histórico e
  só funcionaria se o bundle ainda existisse):

  ```bash
  git fetch [pasta de arquivos do Mac]/branches_apagadas_2026-11-27.bundle \
    refs/remotes/origin/cressman-filter:refs/heads/cressman-filter \
    refs/remotes/origin/global-deviations:refs/heads/global-deviations
  ```

- **Já integradas em `develop` (73 além de `develop` e `main`, em `origin` em 28/11/2026):** `bug-fixes`,
  `docs/atlas-lectk-queue-status-2026-11-09`, `docs/coord-2a-closure-2b-rules-2026-11-13`,
  `docs/d-bench-cds-cancellation-waiver-2026-10-29`, `docs/d-bench-closure-2026-11-01`, `docs/d-bench-documentation`,
  `docs/d-bench-preparation-2026-10-29`, `docs/d-bench-readonly-preflight-namelists-2026-10-29`,
  `docs/dbench-postclosure-energy-diagnostic-20261101`, `docs/dbench-retention-cleanup-20261101`,
  `docs/evolution-autonomy-and-front-D-cleanup-2026-10-28`, `docs/evolution-front-B-closure-2026-10-24`,
  `docs/evolution-front-D-closure-governance-2026-10-28`, `docs/evolution-front-D-formal-closure-2026-10-28`,
  `docs/evolution-gov-09-10-handoff-checklist-2026-10-25`, `docs/evolution-hybrid-operating-model-2026-10-25`,
  `docs/evolution-memory-2026-10-24`, `docs/evolution-notebook-retention-2026-10-24`,
  `docs/frente-2a-registro-dias-pinto-2011`, `docs/frente-2b-amendment-02-2026-11-13`,
  `docs/frente-2b-amendment-03-2026-11-13`, `docs/frente-2b-amendment-04-2026-11-16`,
  `docs/frente-2b-amendment-05-2026-11-17`, `docs/frente-2b-amendment-06-2026-11-17`,
  `docs/frente-2b-phase1-results-2026-11-13`, `docs/frente-2b-phase2-preregistration-2026-11-19`,
  `docs/frente-2b-phase2-results-2026-11-19`, `docs/frente-2b-preflight-amendment-2026-11-10`,
  `docs/frente-2b-retention-correction-2026-11-19`, `docs/frente-2b-round2-results-2026-11-19`,
  `docs/frente-2b-stage0-preregistration-2026-11-09`, `docs/frente-s-state-update-2026-11-26`,
  `docs/front-E-architecture-decision-2026-11-01`, `docs/front-E-closure-2026-11-01`, `docs/front-c-closure-20261025`,
  `docs/front-c-era5-sources-20261025`, `docs/gov-ret-01-rev2-2026-10-24`, `docs/lzv-closure-retention-2026-11-06`,
  `docs/queue-2b-estado-2026-11-26`, `docs/replanning-decisions-2026-11-07`, `docs/retention-gov-ret-01-2026-10-24`,
  `docs/stage-3-closure-2026-11-27`, `docs/stage-3-vertical-levels-2026-11-27`,
  `docs/stage-4-closure-retention-2026-11-25`, `docs/stage-4a-kerchunk-verification-2026-11-23`,
  `docs/stage-4a1-closure-2026-11-23`, `docs/stage-4b2-closure-2026-11-24`, `docs/stage-4b3-closure-2026-11-24`,
  `docs/stage-4bx-closure-2026-11-23`, `docs/stage-4c-closure-2026-11-25`, `docs/stage-4c-user-docs`,
  `docs/stage-4d-closure-2026-11-25`, `documentation`, `feat/stage-4b1-wekeo`, `feat/stage-4b2-arco`,
  `feat/stage-4b3-destine`, `feat/stage-4d-zarr3`, `feature/d-bench-acquisition-methods`,
  `feature/d-bench-benchmark-runner`, `feature/d-bench-timing-instrumentation`, `feature/frente-d-era5-ncar`,
  `feature/readme-publicacao-manual`, `fix/ncar-gdex-clients-d026`, `fix/stage-4a-ncar-cds-kerchunk-default`,
  `fix/stage-4a1-ncar-volume-cap`, `fix/stage-4bx-namelist-and-times`, `fix/track-time-alignment-2026-11-02`,
  `governanca/fluxo-develop-main`, `improvements`, `math-fixes`, `pos-auditoria/dec09-dec11-transparencia`,
  `pos-auditoria/integracao-local`, `test/2a1-boundary-terms`. Esta lista é só um inventário: nada foi apagado por
  esta etapa.
- **Não integradas, mantidas:** `gh-pages` e `joss-submission`.

## 9. [servidor remoto]

Em 27/11/2026 o responsável autorizou uma leitura só de consulta do clone `[área de dados do servidor]/LorenzCycleToolkit` (o
arquivo não rastreado citado na etapa 4). A tentativa de conexão foi em 28/11/2026 e **não foi estabelecida** (`ssh
[servidor remoto]`: tempo esgotado na troca do banner); nada foi lido nem feito lá, e a tentativa não foi repetida. A pendência do
clone continua aberta.

## 10. Pendências e limitações

- NetCDF clássico (v3) truncado **não** é detectado pela verificação do `--wekeo` (o netCDF4 devolve preenchimento);
  a WEkEO entrega NetCDF4/HDF5, que é o que truncou na etapa 3.
- Get a Subset sem tamanho listado falha com erro cru do netCDF4, sem nova tentativa.
- `--choose` não passou pela checagem de 2 pontos de grade (é interativo).
- Arquivo de destino já existente é reaproveitado sem conferência de conteúdo em todas as rotas que não são `--ncar`
  (o `--ncar` confere proveniência e sha256).
- Pedido WEkEO expirado na retomada: a retomada falha em `wait_order`, não tratado.
- Referências do kerchunk: por decisão da Etapa 0, tentativas, esperas e retomada ficaram como estavam (não havia
  defeito, só a mensagem final mudou).
- O Sphinx do env `lorenz` do Mac não roda (falta o módulo `roman`); o build usou o Sphinx do env base.
- Os testes de ARCO e DestinE (42) dependem do zarr e foram pulados no Mac; ficam cobertos pelo CI.
- O CHANGELOG e as páginas de usuário descrevem o estado desta etapa; não há versão nova (Marco B é da etapa 6).

## 11. Fechamento (D-044)

Aprovado pelo responsável, PR #95.

> Nota de 30/11/2026: caminhos e nome do servidor substituídos por rótulos em 30/11/2026; histórico no Git.
