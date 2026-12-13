# Consensus & Integration Workflow

`kolach` reconciles multi-tool outputs into `{output_dir}/annotations/kolach_annotations.tsv` (gene-level summary) and `{output_dir}/annotations/kolach_evidence.tsv` (long-form provenance). See [Output Schemas](schemas.md) for column definitions.

## Integration Logic

1. **Confidence Gating & Disambiguation**: Hits must meet method thresholds to count as confident votes (KOfam bit score ≥ profile threshold, DeepKOALA probability ≥ threshold, eggNOG bit score ≥ 60 and E-value ≤ 1e-5). Sub-threshold predictions are tracked as candidates. Each eggNOG multi-KO seed group is disambiguated independently; singleton and overlapping-group support is preserved.
2. **Consensus by Confident Call Count (3, 2, 1, 0)**:
   - **3 Confident Calls**: All 3 agree → `unanimous`. Exactly 2 agree → `majority` (the 3rd unselected call is preserved in `alternative_kos`). All 3 differ → disjoint conflict.
   - **2 Confident Calls**: Both agree → `majority` (or `unanimous` if only 2 tools were run). Disagree → disjoint conflict.
   - **1 Confident Call**: Supported by another tool's sub-threshold candidate → `single_tool_with_candidate`; sole call → `single_tool`.
   - **0 Confident Calls**: 2 independent sub-threshold candidates agree → `dual_candidate`. KOfam heuristic rescue → `single_tool` (`evidence = kofam(rescued)`). Otherwise → `unannotated`.
3. **Conflict Resolution (`--conflict-strategy`)**:
   - `multiple` *(default)*: Assigns `consensus_level = conflict`, sets `accepted_ko = '-'`, and records all conflicting KOs in `alternative_kos`.
   - `priority`: Assigns `consensus_level = conflict_priority`, selecting the top tool's KO (`kofam > eggnog > deepkoala`) for `accepted_ko` and moving unselected KOs to `alternative_kos`.
4. **Strict Single-KO Policy**: Downstream pathway tools require single-KO calls. `accepted_ko` strictly contains exactly one KO (or `-` if unannotated, multi-KO, or conflicting). Confident minority/dropped calls and corroborated but unresolved candidates are retained in `alternative_kos`; all unselected heuristic-rescued KOfam assignments are also retained, even without cross-tool support. Other uncorroborated sub-threshold candidates are not.

> **Tied majority**: When multiple KOs each have majority support but no single KO is agreed on by a dominant set of tools (e.g. kofam calls `{K1, K2}`, deepkoala calls `{K2}`, eggNOG calls `{K1}`, so `K1` and `K2` each have 2 of 3 votes), the gene is still classified `majority`, but `accepted_ko = '-'` and every tied KO is routed to `alternative_kos` under the strict single-KO policy.

## Workflow Diagram

```mermaid
flowchart TD
    Start["Gene Predictions<br/>(KOfam, DeepKOALA, eggNOG)"] --> Count{"Confident calls<br/>meeting thresholds?"}

    %% 3 calls
    Count -->|"3 calls"| C3{"Agreement?"}
    C3 -->|"3 agree"| Unanimous["consensus_level: unanimous"]
    C3 -->|"2 agree"| Majority["consensus_level: majority<br/>(3rd KO → alternative_kos)"]
    C3 -->|"0 agree"| Conflict{"--conflict-strategy"}

    %% 2 calls
    Count -->|"2 calls"| C2{"Agreement?"}
    C2 -->|"2 agree"| Maj2["consensus_level: majority<br/>(unanimous if 2 tools run)"]
    C2 -->|"0 agree"| Conflict

    %% Conflict resolution
    Conflict -->|"multiple (default)"| ConfM["consensus_level: conflict<br/>(accepted_ko = '-', all to alternative_kos)"]
    Conflict -->|"priority"| ConfP["consensus_level: conflict_priority<br/>(accept top tool: kofam > eggnog > deepkoala)"]

    %% 1 call
    Count -->|"1 call"| C1{"Candidate support<br/>from other tool?"}
    C1 -->|"Yes"| SingleCand["consensus_level: single_tool_with_candidate"]
    C1 -->|"No"| Single["consensus_level: single_tool"]

    %% 0 calls
    Count -->|"0 calls"| C0{"Sub-threshold / Rescue?"}
    C0 -->|"2 candidates agree"| DualCand["consensus_level: dual_candidate"]
    C0 -->|"KOfam rescued"| Rescued["consensus_level: single_tool<br/>(evidence: kofam(rescued))"]
    C0 -->|"None"| Unannotated["consensus_level: unannotated<br/>(accepted_ko = '-')"]
```

## Consensus Categories (`consensus_level`)

| Level | Description | Output Routing |
| :--- | :--- | :--- |
| `unanimous` | All active methods confidently share support for one or more KOs. | Single shared KO is accepted; multiple shared KOs remain alternatives. |
| `majority` | At least 2 methods confidently share support for one or more KOs. | Single agreed KO is accepted; tied KOs remain alternatives. |
| `single_tool_with_candidate` | 1 confident call set corroborated by another tool's candidate. | Single confident KO is accepted; ambiguous confident KOs remain alternatives. |
| `single_tool` | Exactly 1 confident method (or KOfam rescue) without corroboration. | Single KO is accepted; ambiguous KOs remain alternatives. |
| `dual_candidate` | Sub-threshold candidates from at least 2 methods agree. | Single agreed KO is accepted; multiple corroborated KOs remain alternatives. |
| `conflict` | Disjoint calls under `multiple` (default). | `accepted_ko` = `-` (`alternative_kos` = all conflicting KOs) |
| `conflict_priority` | Disjoint calls evaluated by method hierarchy. | A single top-tool KO is accepted; an ambiguous top-tool set remains unresolved in alternatives. |
| `unannotated` | No method produced a confident or corroborated assignment. | `accepted_ko` = `-` (`alternative_kos` = `-`) |
