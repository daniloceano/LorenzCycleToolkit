# Etapa 6 — lançamento da versão 2.1.0 (29/11/2026)

**Estado operacional: LANÇAMENTO CONCLUÍDO (2.1.0; PRs #96–#98).** Retenção do Marco B pendente.

**Natureza:** versão, CHANGELOG, workflows de documentação, promoção para `main`, tags, release, publicação no PyPI,
publicação da documentação e limpeza de branches. Nenhuma mudança de código, testes ou dependências.

## Resumo em linguagem simples

O trabalho do projeto de modernização saiu como a versão oficial **2.1.0** do LECTK. A versão foi preparada em
`develop`, promovida para `main`, marcada com a tag `v2.1.0`, publicada como release do GitHub e no PyPI, com os
mesmos arquivos nos dois lugares. A versão 2.0.0, que estava no PyPI sem tag, ganhou uma tag retroativa no commit que
a gerou. A documentação passou a ser publicada só no GitHub Pages. `develop` foi alinhada com `main` e as 75 branches
já integradas foram excluídas do remoto.

## 1. Versão

- **Versão lançada: 2.1.0.** A recomendação da Etapa 0 era 3.0.0, porque a versão traz mudanças incompatíveis
  (códigos de saída 2 e 3, recusa a sobrescrever resultados, `-o/--outname`, volume vertical único, pisos de
  dependências). O responsável escolheu 2.1.0 em 29/11/2026 (D-052).
- **Mitigação:** o parágrafo "Upgrading from 2.0.0 to 2.1.0", no início da seção 2.1.0 do CHANGELOG e nas notas da
  release, lista tudo o que pode quebrar scripts; cada item corresponde a uma entrada já existente do CHANGELOG.

## 2. Preparação (PR #96)

- `pyproject.toml` e `docs/source/conf.py`: versão 2.0.0 → 2.1.0; URL da documentação no PyPI → GitHub Pages;
  copyright "2024-2026".
- CHANGELOG: `[Unreleased]` vazio; o conteúdo anterior virou `[2.1.0] - 2026-11-29` com o parágrafo de atualização;
  data da 1.1.11 corrigida de 2025-02-26 para 2026-02-26 (data do PyPI).
- Workflows: só `gh-pages.yml`, com `actions/checkout@v4` e `actions/setup-python@v5`, disparo só manual;
  `deploy.yml` (duplicado) removido.
- Conferências relatadas: suíte completa com 776 testes aprovados e 42 pulados (zarr ausente no ambiente local),
  0 falhas; Sphinx com `-W` sem avisos; `twine check` aprovado; instalação do wheel em ambiente vazio (`--help` com
  saída 0, versão 2.1.0 nos metadados); sdist comparado com o da 2.0.0 do PyPI: 66 → 120 arquivos, nenhum ausente
  (novos: 16 módulos em `src/utils/` e 38 arquivos em `tests/`).

## 3. Promoção para `main` (PR #97)

- PR `develop` → `main`, 192 commits; merge commit `1826aef441b961110c0768ef3a598c8665c6561e`.
- CI verde (GitHub Actions e CircleCI) no PR, no push em `main` e no push da tag `v2.1.0`.

## 4. Tags e release

- **`v2.1.0`** (anotada) → `1826aef441b961110c0768ef3a598c8665c6561e`.
- **`v2.0.0`** (anotada, retroativa, D-053) → `d38cda7e37d8e8a3a937a5919640a94bef19e34a`, merge do PR #24
  (19/08/2026 07:57 −03). Evidência de que é o commit publicado:
  - sdist 2.0.0 do PyPI (sha256 `437a377e0bf6f51e0bd3465586dcf70588089a2c9236bf944b6eba71d2daf4d8`): os 50 arquivos
    que vêm do repositório são iguais, byte a byte, aos blobs do commit; os outros 8 são metadados gerados no build
    (`PKG-INFO`, `setup.cfg`, `lorenzcycletoolkit.egg-info/*`);
  - wheel 2.0.0 (sha256 `7aa2315d88dd359dbd4246fe775bf6c2214fa129000afb6be344cfcac19b639c`): 43 de 43 arquivos `.py`
    iguais aos blobs do commit;
  - upload ao PyPI às 11:01 UTC, 4 minutos depois do merge.
- **Release `v2.1.0`** no GitHub ("LorenzCycleToolkit 2.1.0"), marcada como a mais recente, com o parágrafo de
  atualização, os destaques tirados do CHANGELOG e dois anexos (wheel e sdist). Sem release para `v2.0.0`.

## 5. PyPI

- 2.1.0 publicada pelo responsável em 29/11/2026, a partir dos artefatos gerados de um clone limpo no commit do merge:
  - wheel `19452891944f5f594e434ee0959c8be468f20fee6c379e6a58c04fa30e830d46`;
  - sdist `994e08a784a333b04de638ba77797c9cb51ddb5894fdea64d394fbff274b6a5b`.
- Os arquivos baixados do PyPI têm o mesmo sha256 dos anexos da release. Instalação limpa a partir do PyPI verificada
  (versão 2.1.0, `--help` com saída 0).

## 6. Documentação (D-054)

- O endereço do Read the Docs que constava no `pyproject.toml` nunca existiu (responde 404); o link foi corrigido para
  o GitHub Pages.
- Publicada pelo `gh-pages.yml` a partir de `main` (run 46301047804); branch `gh-pages`: `566fb5a` → `54e4722`.
- Página conferida: título com 2.1.0, rodapé "2024-2026"; abrem as páginas das rotas de dados, dos níveis verticais,
  de solução de problemas e os links do README (instalação e contribuição).

## 7. `develop` alinhada (PR #98)

O push direto de `develop` para o commit do merge foi recusado pela proteção da branch. O alinhamento foi feito pelo
PR #98 (`main` → `develop`), com CI verde e merge normal; a árvore de `develop` ficou idêntica à de `main`.

## 8. Branches (D-055)

- **75 branches remotas excluídas:** as 73 listadas no [registro da etapa 5](2026-11-28-stage-5-cleanup.md), §8,
  mais `chore/stage-5-cleanup-2026-11-27` e `release/2.1.0`. Todas estavam contidas em `main` no momento da exclusão
  e nenhuma tinha PR aberto.
- **Sem bundle:** diferente da D-051, cujas branches não estavam integradas, estas não têm commit fora de `main`.
- **Mantidas no remoto:** `main`, `develop`, `gh-pages` e `joss-submission`.
- **Locais:** 24 branches contidas em `develop` excluídas com `git branch -d`. A `gh-pages` local antiga não foi
  excluída (`-d` recusou por não estar contida na `gh-pages` remota) e não foi forçada.

## 9. Pendências

- **Retenção do Marco B** (GOV-RET-01): o servidor de processamento está fora do ar; a inspeção só de leitura está
  preparada e não foi executada.
- **Orientações do responsável, ainda dependentes de manifesto:** segunda cópia da DestinE v2 em dispositivo
  distinto; descarte dos dados NCAR montados e das partes brutas da D-Bench.
- O caminho da área retida da D-Bench não está no [registro de 01/11](2026-11-01-dbench-retention-cleanup.md).

## 10. Backlog novo (não aberto)

- O pacote instala `src` e `tests` como pacotes de nível superior (`[tool.setuptools] packages`).
- PyPI Trusted Publishing e aposentadoria dos jobs de publicação da CircleCI (proposta, não decidida).
- O CHANGELOG lista 1.1.4, 1.1.6 e 1.1.10, que não estão no PyPI.

Aprovado pelo responsável, PR #99.
