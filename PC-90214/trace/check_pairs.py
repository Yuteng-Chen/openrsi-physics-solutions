"""Check the public trajectory's structure and ordering with the standard library."""
from collections import Counter, defaultdict
from datetime import datetime
from pathlib import Path
import json

pairs = defaultdict(list)
previous = None
counts = Counter()
for line in Path(__file__).with_name("events.jsonl").read_text().splitlines():
    row = json.loads(line)
    assert set(row) == {"timestamp", "pair", "stream", "event", "text"}
    assert row["timestamp"].endswith("Z")
    t = datetime.fromisoformat(row["timestamp"].replace("Z", "+00:00"))
    assert previous is None or previous <= t
    previous = t
    assert row["pair"].rsplit("-", 1)[0] == row["stream"]
    assert row["text"].strip()
    pairs[row["pair"]].append(row["event"])
    if row["event"] == "call":
        counts[row["stream"]] += 1

assert all(seq == ["call", "result"] for seq in pairs.values())
assert counts == {"lead": 140, "boundary": 24, "algebra": 53, "terminal": 40,
                  "proof": 39, "computations": 64, "prior-art": 37}
print(len(pairs), "tool pairs in UTC order across", len(counts), "streams")
