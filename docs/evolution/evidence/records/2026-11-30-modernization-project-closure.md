# Encerramento formal do projeto de modernização (30/11/2026)

**Estado: ENCERRADO.** Decisão do responsável em 30/11/2026 (D-058). Registro só documental: código, testes,
dependências, workflows, `main`, tags e releases não mudaram nesta frente.

**Base:** `develop` em `459196f` (PR #100); `main` em `1826aef` (2.1.0); tags `v1.0.0`, `v1.0.7`, `v2.0.0`, `v2.1.0`.

## Resumo em linguagem simples

O projeto começou em 07/11/2026 com um objetivo claro (D-012): incluir no LECTK novas fontes de download de ERA5,
documentar cada uma com honestidade, validar o toolkit contra uma referência externa e entregar tudo numa única versão
oficial (D-013). As seis etapas da fila de 07/11 foram concluídas e a versão **2.1.0** foi publicada. Este registro
fecha o projeto: resume o que foi entregue, o que deu errado ou ficou com ressalva, e o que continua em aberto sem
estar aprovado para execução. Encerrar não prova que o toolkit esteja validado fisicamente; ver as ressalvas abaixo.

## 1. O que o projeto entregou

| Entrega | Onde está registrado |
|---|---|
| **7 rotas ERA5 documentadas** (CDS API, WEkEO, kerchunk, Get a Subset, NCSS, ARCO, DestinE), cada uma com limitações, tempos observados e melhores usos | etapas 2b e 4; [documentação de usuário](2026-11-24-stage-4c-user-docs.md) |
| **Validação externa** (reprodução dos ciclones de Dias Pinto & da Rocha, 2011, com NCEP/NCAR R1) e **conferência interna** dos termos de fronteira | etapas 2a e 2a.1; D-021 e D-022 |
| **Efeito dos níveis verticais** (32 → 13 níveis, 10 casos, medição simples) | etapa 3; [resultados](2026-11-27-stage-3-vertical-levels-results.md) |
| **Arrumação final** das pendências de D-019 | etapa 5, PR #95; [registro](2026-11-28-stage-5-cleanup.md) |
| **Versão 2.1.0** no PyPI, release e GitHub Pages; `v2.0.0` retroativa; branches integradas apagadas | etapa 6; D-052 a D-055; [registro](2026-11-29-stage-6-release-2.1.0.md) |
| **Marco B** de GOV-RET-01: retenções revistas e executadas (152,89 GB apagados pelos manifestos aprovados, 0 falhas) | etapa 6; D-056 e D-057; [registro](2026-11-30-stage-6-marco-b-retention.md) |

## 2. Resultados negativos e ressalvas principais

- **FAIL da 2a.** A comparação com Dias Pinto & da Rocha (2011) terminou em FAIL numérico pré-registrado (53 de 89,
  59,6 %). A conferência interna da 2a.1 não achou erro de fórmula nos termos de fronteira (T1–T5 PASS), mas isso não
  explica o FAIL e não o transforma em validação. O projeto **não demonstrou validação física independente** do toolkit.
- **Reg3.** CA e CE saíram 19–25 % menores que a referência no Reg3, sem explicação pelos termos de fronteira. A
  investigação (candidato inicial: σ e `SIGMA_FLOOR` para CA) **não foi aberta**.
- **Versão.** A Etapa 0 recomendou **3.0.0**, por haver mudanças incompatíveis. O responsável escolheu **2.1.0**
  (D-052). A mitigação é só documental (parágrafo "Upgrading from 2.0.0 to 2.1.0"); quem fixa `<3` recebe mudanças
  incompatíveis.
- **Níveis verticais.** A faixa de 0,2–5,7 % na mediana exclui o termo M (mediana de 14,9 %, classe d). É medição
  exploratória em 10 casos, sem generalização.
- **Consequências aceitas no Marco B (D-056).** A regressão das rotas ficou reduzida ao caso 19790205 (eram 78
  comparações); a recriabilidade dos híbridos C1/C3 da D-Bench não pode mais ser demonstrada (a conclusão de 01/11
  continua documentada); as partes brutas da D-Bench (pedidos purgados no NCAR) e as 5 referências kerchunk da 2b dos
  anos 1980 não existem mais; execuções que dependiam dos 72 links removidos só se refazem com nova aquisição.

## 3. O que continua (nada disso foi aberto)

- **Backlog G–J** da fila de 18/10 e os itens novos listados em [queue.md](../../queue.md): CA/CE do Reg3,
  `--wekeo` com NetCDF clássico truncado, Get a Subset sem tamanho listado, `--choose`, reaproveitamento de destino sem
  conferência, `src` e `tests` instalados como pacotes de nível superior, Trusted Publishing do PyPI e aposentadoria dos
  jobs da CircleCI, versões 1.1.4, 1.1.6 e 1.1.10 do CHANGELOG ausentes do PyPI.
- **Próxima revisão dos retidos:** próxima versão estável ou 30/11/2027, o que vier primeiro (D-057). É gatilho de
  revisão, não autorização de exclusão.
- **Fora do projeto:** "operacionalizar o LEC" (D-045), objetivo de outro projeto.
- **Fora do repositório:** o clone do servidor continua em `c0e3942` (atualização opcional); o checkout local tem
  pendências do responsável.

Encerrar não abre nenhuma frente: qualquer trabalho novo depende de decisão e escopo específicos do responsável.

## 4. Remoção de caminhos pessoais da documentação (mesma frente)

**Por quê.** Onze registros desta pasta traziam o nome da conta de usuário no servidor e pontos de montagem. A conferência
anterior ("sem IP, host, credencial ou caminho do Mac") não cobria esses itens.

**O que mudou.** Em cada registro alterado, cada caminho e o nome do servidor foram trocados por um rótulo estável e **nada
mais** foi alterado no texto, exceto uma nota datada ao final:

| Rótulo no repositório | O que representa |
|---|---|
| `[área de dados do servidor]` | pasta de trabalho do responsável na área principal de dados do servidor |
| `[volume de dados do servidor]` | o sistema de arquivos dessa área principal |
| `[área de preservação no segundo disco]` | a área de usuário no segundo disco, onde ficam as cópias de preservação |
| `[ambientes conda do servidor]` | a pasta dos ambientes conda do responsável no servidor |
| `conta do responsável no servidor` | o nome da conta de usuário |
| `[servidor remoto]` | o servidor de processamento (apelido e nome de rede) |
| `[pasta de arquivos do Mac]` | pasta no computador do responsável onde ficava o bundle das branches apagadas em 27/11 |
| `[pasta de credenciais de benchmark]` | pasta no servidor com credenciais usadas nos benchmarks (conteúdo nunca lido nem copiado pelos agentes) |

Registros alterados: `2026-11-19-stage-4a-routes-and-fixes`, `2026-11-23-stage-4b1-wekeo`, `2026-11-24-stage-4b2-arco`,
`2026-11-24-stage-4b3-destine`, `2026-11-25-stage-4-retention`, `2026-11-25-stage-4d-zarr3-destine-v3`,
`2026-11-27-stage-3-retention`, `2026-11-27-stage-3-vertical-levels-preregistration`,
`2026-11-27-stage-3-vertical-levels-results`, `2026-11-28-stage-5-cleanup`, `2026-11-30-stage-6-marco-b-retention`.

**Correspondência rótulo → caminho real.** Fica **fora do Git**, com o responsável e na área de preservação do servidor;
é necessária para a revisão de D-057, porque os nomes das pastas retidas continuam nos registros. O histórico do Git
anterior a esta troca **não foi reescrito** e ainda contém os caminhos originais.

**Nome do servidor.** O apelido do servidor, que também era o nome de rede usado na conexão (`ssh`), foi trocado em todo
o `docs/` pelo rótulo `[servidor remoto]`, com os artigos ajustados ("na" → "no", "da" → "do"). No arquivo `2026-11-24-stage-4b2-code-hashes.tsv`,
a coluna de hashes da execução 2 passou a se chamar `sha256_servidor_run2_code` (arquivo de dados, sem nota). D-034
e D-040 em `decisions.md` e as notas de `queue.md` também foram ajustadas.

**Bundle das branches apagadas em 27/11.** O responsável decidiu, em 30/11/2026, descartar a cópia
`branches_apagadas_2026-11-27.bundle` (as branches `cressman-filter` e `global-deviations` não estavam integradas; ver D-051).
A decisão e o descarte foram do responsável, no próprio computador; este registro não verifica a exclusão. Depois dela, as
duas branches só são recuperáveis enquanto o GitHub mantiver seus commits (`bea4ee3` e `1dfd64c`), o que não foi verificado.

**Não substituído, por decisão de escopo:** caminhos relativos ao diretório pessoal que são nomes padrão de credenciais de
serviços (`~/.cdsapirc`, `~/.hdarc`, `~/.netrc`), por serem a instrução ao usuário, e `~/.cache/lectk` e pastas `~/lectk_…`
do servidor, que não contêm nome de usuário.
