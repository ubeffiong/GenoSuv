# Sharing policy as code

Rules for sharing pathogen sequence data are not settled: national authorities decide first, and repositories and the access-and-benefit-sharing system are still being negotiated. GenoSuv therefore does not hard-code a destination. The owner of the data writes a policy file; every release is checked against it and written to a tamper-evident ledger.

**GenoSuv never uploads anything.** `share apply` writes a file; a person sends it.

## The model

| Term | Meaning |
|---|---|
| tier | how far a field may travel: `national_only` < `aggregate` < `open` |
| field tier | the most open tier a field may reach. A field the policy does not name is `national_only` (unknown is restricted) |
| record | released only if it carries consent (when the policy requires it) and its embargo has passed |
| destination | a named place with the least restrictive tier it receives. It only gets fields whose tier is at least that open |

The vocabulary (tiers, consent, terms) should be agreed with your national authority before you rely on it. GenoSuv cannot know whether a repository will accept a file, and it cannot decide your legal terms.

## Steps

1. `genosuv share template > policy.json`, then edit it: owner, origin country, terms, `field_tiers`, `destinations`, consent and embargo field names.
2. `genosuv share check --policy policy.json` lists problems (errors make the policy unusable; exit 2).
3. `genosuv share plan --policy policy.json --records samples.tsv --destination public_repository` prints counts and field names only, never a value. Exit 3 when nothing could be released.
4. `genosuv share apply ... --out release.tsv --ledger sharing_ledger.jsonl --purpose "why"` shows the plan and exits 21 without writing. Add `--yes` to write the release file and the ledger entry.
5. `genosuv share ledger sharing_ledger.jsonl` verifies the hash chain and lists the releases. Exit 3 if the chain is broken.

## Guarantees and limits

* Records without consent, or still under embargo, are withheld and counted by reason.
* A destination at the `aggregate` level is refused for record-level export. Pooled counts go through the dashboard and export path, which apply the small-count rule (`genosuv/disclosure.py`, minimum 3, default 5).
* An empty release is refused.
* The ledger is append-only and each entry carries the hash of the one before it, so editing or removing an entry is detected. It proves integrity of the file, not who held it.
* Tested on synthetic records only (`genosuv drill`). Not reviewed by a data-protection or legal adviser.

Exit codes: 0 done; 2 bad input or policy; 3 nothing released or ledger broken; 21 plan shown, nothing written.
