# Difference tables that never vanish modulo 11

**Eric Andrei Pupaza Mateica** · [ORCID 0009-0002-7693-8196](https://orcid.org/0009-0002-7693-8196) · Escuela de Ingeniería y Arquitectura (EINA), Universidad de Zaragoza

Preprint: [doi:10.5281/zenodo.24733901](https://doi.org/10.5281/zenodo.24733901)

## Results

A sequence over F_p is **nowhere vanishing (NV)** if no entry of its difference table is zero. The NV sequences for p ≤ 7 were classified in [difference-table-mod-p](https://github.com/0xeriic/difference-table-mod-p), which conjectured that for every odd prime p they are all eventually periodic.

**Theorem.** The conjecture holds for p = 11, and the set X_11 of NV sequences over F_11 is determined exactly.
- |X_11| = 61 487 960, of which 41 784 360 are purely periodic.
- Every NV sequence is periodic from index 11 on, and from there it satisfies a linear recurrence of order at most 25.
- The minimal periods are 2, 3, 4, 5, 6, 10, 12, 15, 20, 22, 30, 40, 55, 60, 66, 110, 120, 190, 266 and 798.
- The number of NV words of length n over F_11 is bounded in n. Its maximum is 229 321 090 360, reached at n = 22.

**Method.** The proof is computer-assisted.
- Because of the period 798, the Fine–Wilf argument used for p ≤ 7 would need words of length about 1750.
- Instead, periods are replaced by linear complexity, and the Fine–Wilf theorem by Massey's theorem on shift-register synthesis. This needs only words of length 600.

**Two families.** For every prime p ≥ 5:
- The roots of t^{p+1} − t + 1 lie in F_{p³}, because the Frobenius acts on them as the Möbius map z ↦ 1 − 1/z, of order 3.
- The roots of t^p + t − 1 lie in F_{p²}.

So the solutions of the corresponding recurrences have periods dividing p³ − 1 and p² − 1.
- For p = 11, the periods 266 and 798 come from u_{i+12} = u_{i+1} − u_i and its reversal.
- Most sequences of period 120 come from u_{i+11} = u_i − u_{i+1} and its reversal.

## Repository contents

- `paper/`: the note (`nonvanishing_mod_11.pdf`) and its LaTeX source.
- `code/`
  - `extraer_p.cpp`: depth-first search over NV words of length N with Berlekamp–Massey; it stores the prefixes. The prime is set at compile time with `-DPP=`. `extraer.cpp` is the version with p = 11 fixed that was used for the paper.
  - `poda.cpp`: closure under S and T, periods, preperiods, shift type and polynomials. It writes `X11.bin`.
  - `verificar.cpp`: exact batch verifier, without hashing.
  - `fwlc.c`: an independent implementation of the search, with hashing.
  - `cntpar.c`: counts of a_p(n) for small n.
  - `comprobaciones.py`: the bound F = 261, the two families, SymPy checks and a direct NV check.
- `data/`
  - `poda11.txt`, `poda7.txt`: output of the closure for p = 11 and p = 7. The p = 7 run reproduces the classification of the earlier paper.
  - `polinomios.txt`, `polinomios_p7.txt`: minimal polynomials.
  - `a11_n1_40.txt`, `a13_n5_15.txt`: values of a_11(n) and a_13(n).
  - `logs_busqueda_p11/`: logs of the 16 search processes.
  - `fwlc_p11_salida.txt`: linear-complexity histogram from `fwlc`.
  - `comprobaciones.txt`: output of `comprobaciones.py`.
  - `verificacion_lotes.md`: summary of the exact batch verification (in Spanish).
  - `SHA256SUMS.txt`: SHA-256 hashes of the code and data files.
- The large intermediate files (the candidate files, about 790 MB in all, and `X11.bin`, 787 MB) are not included; the commands below regenerate them.

## Reproduction

```
g++ -O3 -march=native -std=c++20 -DPP=11 extraer_p.cpp -o extraer
for w in 0..15:  ./extraer 600 80 60 7 16 $w cand_$w.bin > log_$w.txt     (about 17 min with 16 processes)
g++ -O3 -march=native -std=c++20 -DPP=11 poda.cpp -o poda11
./poda11 cand_*.bin > poda11.txt                                           (about 1 min; writes X11.bin)
python comprobaciones.py X11.bin                                           (about 15 min)
```

On Windows, `extraer` needs a larger stack, for example `-Wl,--stack,268435456`.

Control run for p = 7: `extraer` (`-DPP=7`) with `400 80 60 3 1 0 cand7.bin`, then `poda` (`-DPP=7`) on `cand7.bin`.

## Use of AI

This research was carried out with substantial assistance from AI systems (Anthropic's Claude, and OpenAI's GPT through Codex, which wrote `verificar.cpp`). AI agents drafted proofs, wrote and ran the code, and checked the results. The author directed the work, reviewed it and takes full responsibility for its content.

## License

- Paper (`paper/`): [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
- Code and data: MIT (see `LICENSE`).

## Citation

> E. A. Pupaza Mateica, *Difference tables that never vanish modulo 11*, Zenodo preprint, 2026, doi:10.5281/zenodo.24733901.
