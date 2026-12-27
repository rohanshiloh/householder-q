# The Householder Transformation — QR and Least Squares in q/KDB+

A regression that survives collinear factors, and updates tick by tick. One reflection, built up to a QR
least-squares fit, then a streaming fit that keeps one small R per symbol and merges across partitions.

Read it at **[rohanshiloh.github.io/householder-q](https://rohanshiloh.github.io/householder-q/)**.

rohanshiloh@outlook.com

## Files

| File | What it is |
|---|---|
| `hh.q` | Reflection, QR, least squares, streaming fold/merge, a tickerplant subscriber (`.hh`) |
| `dump.q` | The tests, PASS or FAIL, then timings; writes `dumpResults.txt` |
| `mirror.py` | `hh.q` in NumPy: the source of the article's figures; needs no q |
| `index.html` | The article |

## Run

```sh
cd ~/Code/householder-q
q dump.q
```

```sh
cd ~/Code/householder-q
python3 mirror.py
```

Requires kdb+ 4.0 or later, or KDB-X. Pure q, no libraries.
