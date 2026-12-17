# Time-stamped research trajectory

[events.jsonl](events.jsonl) contains 397 paired Codex tool calls and results in original UTC order on 17 December 2026. Use the raw file for line-by-line reading. Each object carries a timestamp, a stream alias, a pair identifier, an event type (call or result) and the redacted tool text. The timestamps on calls and returns come from the source records. The pair identifiers are local to this export. An asynchronous process may report its output through a later poll.

| Stream | Pairs | Content |
|---|---:|---|
| lead | 140 | Problem selection, reductions, failed and successful computations, uniform theorem |
| boundary | 24 | Word endpoints and one-sided cancellation |
| algebra | 53 | Exploratory algebra and checks |
| terminal | 40 | Path-vector constraints and small examples |
| proof | 39 | Review of the proof and hypotheses |
| computations | 64 | Alternative rank calculation and diagonal tests |
| prior-art | 37 | Search for earlier results and scope comparison |

The six auxiliary sessions ran in parallel with the main one. All seven research streams used OpenAI Codex with gpt-6.3-astra at high effort. The [work log](../log.md) indexes key events. For example, inspect the call of lead-112, the correction in lead-114 and the subsequent leading-degree proof in lead-118. The first drafts and failed scripts are historical evidence. Use [the technical note](../paper.pdf) and the released code to evaluate the final argument.

## Export boundaries

This is a topic-specific export of recorded tool interactions. It omits conversation messages, account details, local paths and machine management, unrelated tasks and duplicated inherited context. Outside source dumps are reduced to search evidence, selected lines or pointers to the [pinned sources](../SOURCES.md). Some lines are masked in full where private metadata was interleaved. A tool return may already be truncated by the original runner. Short process and cell references do not identify the source accounts. No prompts or private chat transcripts are supplied. No new events have been synthesized from the final paper.

The export is intended for inspection. Some early commands refer to temporary files, shell helpers and superseded drafts. For a repeatable run, follow the [replay instructions](../README.md#minimal-replay). To check the order and pairing offline, run the following from the material directory.

```sh
python3 trace/check_pairs.py
```
