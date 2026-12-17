"""Fetch only the proposal files required by the small base cases and direct tests."""
from pathlib import Path
import hashlib, urllib.request
BASE="https://raw.githubusercontent.com/DelicateNorman/pc-open-questions-20261216/a273f64d40f29fd4430cf1324846f724d16511a8/square/"
hashes={'algebra.py': '22177e39e687b0fd7d625d2059892528a173ead1367dc4394fc541eb08a45727', 'interpolate.py': '3e29f33c5ef35fac174605039b2684f616ab67d067f661676cda9f56a96d393b', 'minus.json': 'b5e57fee010b43686a2d494dc5e57898011f5be818ce274ca8925aa30e91980a', 'piv4.json': '1334970384ce35a77fc0c6103045932fe3df3f58b6513aa1f1cd53309289c6ab', 'piv8.json': '0351ffab8611bd8e9ac1dd9143227f35b0652dcbce8751e6d7b1b8dc9d0cf15c', 'rank.py': '223516a3b4835094cca4ff301d906ff550ac0bb096fce96eabea3543a38550f8', 'verify.py': '04720fc60d0d66e05dae12cc916ac3d3ce958473c8a3658608af1d28b33c6946'}
dest=Path(__file__).resolve().parent/'hard'/'src'
dest.mkdir(exist_ok=True)
for name,sha in hashes.items():
    target=dest/name
    data=target.read_bytes() if target.exists() else urllib.request.urlopen(BASE+name,timeout=45).read()
    if hashlib.sha256(data).hexdigest()!=sha: raise ValueError(name)
    if not target.exists(): target.write_bytes(data)
    print("verified",name)
