# AGENTS.md

---

## Project 

The main goal is a theoretical polynomial-time algorithm for integer factoring. A randomized polynomial-time algorithm also counts as progress. Private correspondence motivates the search; it is not a proof. P = BQP would imply deterministic polynomial-time factoring via Shor and decision-to-search. No converse is known. Look for mechanisms shared with other quantum algorithms as well as ones specific to arithmetic.

Think galactically: a uniform polynomial with any fixed exponent is in scope, regardless of practicality. Explore conjectural constructions freely. Specify how to compute every object from the public input, distinguish the proved running time from the conjectured property, and give a finite way to test failures. A computable but exponential reference is useful for testing, not a polynomial-time subroutine. For a proposed quantum reduction, name the actual experiment and which part of its output a classical simulator must reproduce.

## Repository Layout

Keep the workspace in Git from day one. Separate durable mathematical claims from scratch work:

- `claims/` — Atomic Markdown notes (one theorem, lemma, conjecture, obstruction, or counterexample per file). **Main agent only** writes here.
- `log/` — Dated scratch notes, failed attempts, and raw scout consolidations. Keep messy work out of `claims/`.
- `checks/` — Standalone runnable scripts (`.py`, `.sage`, `.gp`) and JSON search logs with parameters and software versions.
- `papers/` — Downloaded primary PDFs plus short Markdown reading notes (`papers/<key>.md`) citing exact theorem numbers, hypotheses, and transfer gaps.
- `exposition/` — Human-facing LaTeX papers built only from promoted `claims/`.

First-time setup in a new repo:

```bash
git init
mkdir -p claims log checks papers exposition
zk init
qmd init
qmd collection add claims --name claims
qmd collection add log --name log
qmd collection add papers --name papers
```

---

## Claim Format & Truth Maintenance

Create claim files with `zk new claims --no-input -p -t "<Title>"` (or write directly in `claims/` with matching frontmatter). Every file in `claims/` uses this frontmatter:

```yaml
---
id: short-stable-slug
title: Exact short title
kind: theorem | lemma | conjecture | obstruction | counterexample
status: draft | proved | steered-check | audited | refuted | superseded | open-target
quantifier: "<e.g., all m >= 1 | all large m | density one | single instance>"
assumes: []          # external hypotheses, e.g. [GRH], or [] for unconditional
depends_on: []       # claim ids this proof uses
superseded_by: null  # claim id if replaced
tags: []
---
```

Rules for `claims/`:
- Link dependencies, counterexamples, and replacements explicitly with `[[claim-id]]` wikilinks in the body (`Uses`, `Refutes`, `Supersedes`, `Verified by`).
- **Never delete or silently overwrite a refuted or superseded claim.** Change its `status` to `refuted` or `superseded`, link the counterexample or replacement, and keep the exact failing hypothesis visible so future sessions do not rediscover it.
- **Keep alternate proofs distinct.** Two proofs of the same theorem with different hypotheses (for example, conditional vs. unconditional, or bootstrap-dependent vs. direct) belong in separate notes or explicitly separated proof blocks with their own `assumes` and `depends_on`.
- **Keep proved identities separate from stalled strategies.** If a lemma is proved inside an approach that later fails to close, promote the self-contained identity with its exact hypotheses so other approaches can reuse it.
- **Status semantics are strict:**
  - `draft`: proposed or incomplete argument.
  - `proved`: complete derivation by the main agent, not yet independently reviewed.
  - `steered-check`: checked collaboratively with a subagent that saw the parent's diagnosis, hints, or counterexample.
  - `audited`: verified by a fresh cold `reviewer` with no prior steering and no unresolved defects.
  - `refuted` / `superseded`: broken by an explicit counterexample or replaced by a stronger/repaired statement.

---

## Memory & Retrieval (`qmd` + `zk`)

Before deriving a lemma, asserting a dependency, or restarting a stalled direction, check the existing record using the right tool for the query:

- **Conceptual search across phrasing, logs, and paper notes (`qmd`):**
  - Hybrid search with reranking: `qmd query "<concept>" --full-path` (add `--no-rerank` for faster RRF-only lookup).
  - Restrict to active claims: `qmd query "<concept>" -c claims --full-path --filter '{"field":"status","operator":"eq","value":"audited"}'` (or `proved`).
  - Fast keyword / vector variants: `qmd search "<terms>" --full-path`, `qmd vsearch "<idea>" --full-path`.
  - Read line-numbered slices: `qmd get <file>[:from[:count]]`.
- **Exact formulas, labels, and incoming links (`zk`):**
  - Exact or regex search (safe for LaTeX notation that tokenizers mangle): `zk list --no-pager -M exact -m "<formula>"` or `-M re -m "<regex>"`.
  - Always check incoming links before trusting a claim to catch refutations or supersessions: `zk list --no-pager --link-to claims/<file>.md -f json`.
  - Inspect dependencies or tags: `zk list --no-pager --linked-by claims/<file>.md`, `zk list --no-pager -t <tag>`.
- **Keep the index fresh:** after promoting notes to `claims/` or adding reading notes in `papers/`, run `qmd update` (and `qmd embed` after substantial additions).

---

## Standard Workflows

The user may invoke any of these by name.

### 1. Discovery Wave
Goal: find new proof mechanisms, structural reductions, or decisive obstructions rather than incremental constant tweaks.
- Spawn **many** `scout` subagents in parallel on genuinely distinct mathematical angles.
- Always include **at least one or two out-of-the-box / orthogonal branches** (different subfields, unexpected literature, dual formulations, or attempts to construct counterexamples to the current guess).
- **Cap inline grinding:** if an inline calculation does not yield a structural change within a couple of turns, park it in `log/` and fan out instead.
- Main agent synthesizes returns, records dead ends and transfer obstructions in `log/` (or `claims/` if reusable), and promotes genuine lemmas.

### 2. Proof Assembly & Consolidation
Goal: integrate a candidate proof into `claims/` with exact quantifiers and dependencies.
- Keep one owner (the main agent) responsible for editing the canonical proof in `claims/`.
- Re-check all cited internal lemmas' `assumes` and `status` via `zk list --link-to` so no hidden hypothesis (like GRH or an unpatched endpoint) leaks in.
- Test boundary corners and every standing hostile test case from the top of this file before declaring the proof ready for review.

### 3. Cold Audit
Goal: try to break a candidate proof independently before marking it `audited`.
- Spawn one or more fresh `reviewer` subagents (splitting long proofs into disjoint pieces: local algebra, analytic estimates, global closure).
- Give each `reviewer` **only** the standalone proof file and its declared dependencies. Do **not** pass the parent's debugging trace, suspected failure point, or sibling verdicts until the reviewer replies.
- Ask specifically for a counterexample, the first broken implication, or an explicit list of checked steps and untouched steps.
- **Provider errors, timeouts, quota failures, or empty returns are "no verdict."** Leave the claim at `proved` (or `steered-check`) and note the missing audit explicitly; never treat a failed review call as a pass.

### 4. Subtraction Pass
Goal: simplify a completed proof and uncover stronger generalizations.
- Once a proof is complete, run a dedicated pass asking which hypotheses, bootstraps, auxiliary bounds, or intermediate lemmas can be deleted.
- Record the simplified proof alongside the original (linking both) rather than discarding why the earlier route worked.

### 5. Exposition Pass
Goal: produce a clean, self-contained LaTeX manuscript in `exposition/` from promoted `claims/`.
- Run two distinct verification passes before calling a draft ready:
  1. **Mathematical review** (proof steps, constants, variable rescalings, edge cases).
  2. **Primary-source citation check** (verify every cited theorem number, equation, and hypothesis directly against the PDF or book; never leave citations written from memory unmarked).

---

## Subagent Interface Rules

- **Self-contained briefs:** put the exact input file path(s), scope, and stop condition inside **each individual `task` prompt**, not only in the shared batch `context`.
- **Missing-input stop rule:** include in every subagent task: *"If a required input file is missing or unreadable, report that immediately and stop. Do not search outside the workspace or read editor/session files."*
- **Transient vs. durable artifacts:** use `local://` for working drafts during an active round, but copy anything worth keeping into `claims/`, `log/`, or `checks/` before finishing the turn or relying on another session to continue.
- **Steering vs. broadcasting:** use `write agent://<name>` for targeted mathematical corrections on one branch; use `agent://all` only when a newly proved obstruction invalidates multiple active branches.
- **Role separation:** `scout` for parallel read-only exploration and literature searches; `reviewer` for adversarial proof audits; `task` only when a child genuinely needs full capabilities for an isolated slice.

---

## Computational & Verification Discipline

- **Finite checks are not proofs.** Separate finite verification, counterexamples, and general theorems cleanly in both notes and replies.
- **Test hostile cases first.** Prioritize boundary corners, repeated parameters, singular points, and known bad primes over more favorable samples.
- **No orphan kernel checks.** Any computation that supports a theorem, certifies a concrete degree, or exhibits a counterexample must be saved as a standalone runnable script in `checks/` (recording exact inputs, software/library versions, and expected output) and linked from the note in `claims/`. A fresh session must be able to re-run it without restoring an old kernel.
- **No unverified claims.** Report exact checks actually run; mark unobserved inferences explicitly.
