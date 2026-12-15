# Data and reproduction guide

Read [the finite argument](method.md) first. Every mask selects a union of nonidentity relations. Mask counts allow isomorphic repetitions, overlap between experiments and repeated pseudorandom draws.

| Folder | Input | Mask trials |
|---|---|---:|
| This directory | 161 full abelian power partitions and 706 further automorphism partitions | 4,469,840 |
| normal | 430 distinct spectral tables for 655 nonabelian groups of rank at most 18 | 8,029,752 |
| primitive | 347 retained unordered-pair orbital partitions from 999 primitive actions | 5,196 |
| high | 173 tables of ranks 19–32, exhaustive | 29,560,930,304 |
| high | 21 tables of higher ranks, sampled | 88,080,384 |

The first three rows test independent real weights per edge class. They account for 247,521,475,107 active systems. The last two rows test one real affine parameter. The control is the 112-vertex example, outside all totals.

## Offline checks

Run `bash verify.sh` here for the main archive checks or use the [supplement runner](../verify.sh) for the independent implementations too. See [the independent audit](../review/high/audit.md) for subtleties of the affine run. The code and logs here incorporate the 64-bit counter replay. The archived high-rank hits are gzip files. The verifier expands them to a temporary directory before checking the raw hashes. Output order can vary between CUDA runs.

## GPU replay

Run in a separate copy to preserve the archived receipts. The four runs use CUDA with nvcc, sm_90 and devices 0 through 7. The recorded hardware was eight NVIDIA H20-3e devices. The following commands regenerate raw output and the CPU decisions. For the high-rank stage check that the stderr summary reports zero unresolved tests and eight controls. Its input has one line per spectral table, giving its label, order, rank, multiplicities and row-major eigenvalues.

```sh
set -eo pipefail
for dir in . normal primitive; do
  (cd "$dir" && bash run.sh && python3 -B report.py)
done
(
  cd high
  bash run.sh
  c++ -O3 -std=c++17 lp.cpp -o lp
  cat hits?.txt | ./lp > unresolved.txt 2> lp.log
  cat lp.log
  for f in hits?.txt; do gzip -nc "$f" > "$f.gz"; done
  python3 -B check.py
)
```

To repeat the auxiliary GPU Gram calculation from this directory, install PyTorch with CUDA support. The separate exact CPU certificate in the supplement does not require PyTorch.

```sh
(cd ../radius && for i in 0 1 2 3 4 5 6 7; do PYTHONPATH=../.. python3 -B gram.py "$i"; done)
```

## Optional catalogue regeneration

The archive contains the input tables. They were generated with GAP 4.12.1, SmallGrp 1.5.3 and PrimGrp 3.4.4. Other versions may order group elements differently. The independent order count comparison uses [OEIS A000001](https://oeis.org/A000001) through an ordered count digest.

```sh
(cd normal && gap -A -T -q -r groups.g | gzip -c > groups.txt.gz && python3 -B build.py && python3 -B make.py > schemes.txt)
(cd primitive && gap -A -T -q -r perm.g > perm.txt && python3 -B make.py > schemes.txt)
python3 -B make.py > schemes.txt
(cd high && python3 -B generate.py > high.txt)
```
