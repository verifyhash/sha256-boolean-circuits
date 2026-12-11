# SHA-256 Boolean Circuits: 109,078 Gates (21,827 ANDs), 5-for-5 NIST Dominance, and AND-Depth 448

Verified straight-line Boolean circuits strictly over the 2-input gate basis `{AND, XOR, XNOR}` (**zero `NOT` gates, zero dead gates**) implementing the **FIPS 180-4 SHA-256 compression function** for both official NIST `usnistgov/Circuits` benchmark variants:

1. **`SHA256-Input512`** (512-bit message block with fixed FIPS 180-4 IV → 256-bit state)
2. **`SHA256-IV256+Input512`** (768-bit input: 256-bit chaining IV + 512-bit message block → 256-bit state)

## Headline Results & Literature Comparison

### 1. `SHA256-Input512` (512 inputs → 256 outputs, fixed FIPS 180-4 IV)

| Circuit / Source | Total Gates | AND | XOR | XNOR | NOT | Gate Depth | AND-Depth | Notes |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| **NIST `usnistgov/Circuits` (`sha256-input512.slp`)** | **115,882** | **22,385** | 89,248 | 3,894 | 355 | **5,403** | **1,604** | Official NIST fixed-IV SLP benchmark |
| **`sha256_input512_min_gate`** *(this release)* | **109,078** | **21,827** | 77,036 | 10,215 | **0** | **5,159** | 1,604 | Smallest gate & AND count in this release (`-6,804g`, `-558A`, `-355 NOT` vs NIST) |
| **`sha256_input512_strict_dom`** *(this release)* | **109,900** | **22,355** | 77,346 | 10,199 | **0** | **5,036** | **1,560** | Strictly improves NIST on all 5 metrics simultaneously (`-5,982g`, `-30A`, `-355 NOT`, `-367 GD`, `-44 AD`) |
| **`sha256_input512_shared_bk`** *(this release)* | 128,989 | 34,300 | 80,201 | 14,488 | **0** | **2,364** | **1,077** | Low-overhead shared-`T1` Brent–Kung (`2.29×` lower GD, `1.49×` lower AD vs NIST) |
| **`sha256_input512_min_ad`** *(this release)* | 177,893 | 59,314 | 98,669 | 19,910 | **0** | **1,049** | **448** | Lowest depth in this release: exact `7.00 AD/round` (`3.58×` lower AD, `5.15×` lower GD vs NIST) |

### 2. `SHA256-IV256+Input512` (768 inputs → 256 outputs, variable IV + block)

| Circuit / Source | Total Gates | AND | XOR | XNOR | NOT | Gate Depth | AND-Depth | Notes |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| Bristol Fashion (`sha256.txt`, 768-in: 512 msg + 256 IV) | 135,073 | 22,573 | 110,644 | 0 | 1,856 | — | 1,607 | Smart et al. MPC-Circuits variable-IV baseline |
| Häner & Soeken (arXiv:2006.03845, depth-opt Bristol) | — | 450,447 | — | — | — | — | 1,519 | XAG multiplicative-depth optimization of Bristol SHA-256 |
| J. Posner (`shachain-mpc`, Sep 2026, self-reported) | — | 55,304 | — | — | — | — | 457 | Carry-save + Sklansky SHA-256 (`AD=457`, `55,304` ANDs; BK: `AD=650`, `51,440` ANDs); IV model unspecified, no gate list released |
| Goldfeder (2015 / CGGN17, compression) | 116,246 | 22,272 | 91,780 | 0 | 2,194 | — | — | Optimized MPC/ZKCP compression circuit (like-for-like vs variable-IV below: `-4,261g`, `-6A`, `-2,194 INV`) |
| **NIST `usnistgov/Circuits` (`sha256-iv256+input512.slp`)** | **118,287** | **22,632** | 92,802 | 2,840 | 13 | **5,458** | **1,607** | Official NIST variable-IV SLP benchmark |
| **`sha256_iv256_input512_min_gate`** *(this release)* | **111,985** | **22,266** | 79,384 | 10,335 | **0** | **5,236** | 1,607 | Smallest gate & AND count in this release (`-6,302g`, `-366A` vs NIST; `-23,088g`, `-307A` vs Bristol; `-4,261g`, `-6A` vs Goldfeder) |
| **`sha256_iv256_input512_strict_dom`** *(this release)* | **112,441** | **22,596** | 79,459 | 10,386 | **0** | **5,188** | **1,596** | Strictly improves NIST on all 5 metrics simultaneously (`-5,846g`, `-36A`, `-13 NOT`, `-270 GD`, `-11 AD`) |
| **`sha256_iv256_input512_shared_bk`** *(this release)* | 131,808 | 34,944 | 82,031 | 14,833 | **0** | **2,395** | **1,075** | Low-overhead shared-`T1` Brent–Kung (`2.28×` lower GD, `1.49×` lower AD vs NIST) |
| **`sha256_iv256_input512_min_ad`** *(this release)* | 181,843 | 60,482 | 100,878 | 20,483 | **0** | **1,107** | **455** | Lowest depth in this release (`3.53×` lower AD vs NIST; `-2` AD vs Posner `457` at `+5,178` ANDs, and fixed-IV `min_ad` reaches `AD=448`, `-9` AD vs `457` at `59,314` ANDs, with complete verified `.slp` gate lists) |

All eight circuits pass 256-vector bitsliced verification against FIPS 180-4 single-block compression and Python `hashlib.sha256`, with zero dead gates, zero `NOT` gates, and must-fail mutation controls. No claim of proven global lower-bound optimality is made; descriptions refer to trade-offs among the circuits in this release.

## Architectural & Mathematical Summary

1. **Exact Column-DP Bit-Heap Compression:** Multi-operand modular additions (`W[t]`, `T1[t]`, `a_new`, `e_new`) are compressed mod $2^{32}$ by column-level dynamic programming selecting between Boyar–Peralta 1-AND full adders (`1 AND + 4 XOR`), half adders (`1 AND + 1 XOR`), 0-AND constant-1 splitting ($v + 1 = (\sim v) + 2v$), 2-gate/3-gate constant-1 full adders $\mathrm{FA}(a, b, 1)$, and automatic round-constant polarity negation ($\sim T_1 = \sum (\sim x_i) + ((k - 1 - K_t) \bmod 2^{32})$). On isolated additions this matches Ido Rosenbaum's Lean 4 formally verified exact multiplicative complexity bounds (ePrint 2026/3158, e.g., $x + y + 2 \bmod 2^{32} = 60$ ANDs).
2. **Cross-Round Majority Difference Reuse:** Writing $\mathrm{Maj}(a_t, b_t, c_t) = b_t \oplus ((a_t \oplus b_t) \land (b_t \oplus c_t))$ reuses $b_t \oplus c_t = a_{t-1} \oplus b_{t-1}$ from round $t-1$, eliminating `32 × 63 = 2,016` XOR gates with zero extra AND gates.
3. **Zero-Duplicate Polarity-Tracked Synthesis (`0 NOT`):** Applying the pigeonhole principle to the three input polarities of each `FA(a, b, c)`, polarity-aware `HA`/`FA1` pairing, and $\mathrm{Ch}(\sim e, f, g) = \mathrm{Ch}(e, g, f)$ eliminates `NOT` gates and avoids `(XOR, XNOR)` gate duplication.
4. **Structural & Fixed-IV Fusion:** Fusing `W[62..63]` directly into `T1[62..63]` bit heaps, fusing final additions `H[0]` and `H[4]` into round 63, and (for fixed-IV `SHA256-Input512`) bypassing `T1[0]` in round 0 and absorbing constant `d_1..d_3` into `T1'[1..3]` saves 558 AND gates relative to NIST `sha256-input512.slp` (and variable-IV `min_gate` at 22,266 ANDs saves 366 ANDs vs NIST `sha256-iv256+input512.slp`, 307 ANDs vs Bristol Fashion `sha256.txt`, and 6 ANDs + 4,261 total gates vs Goldfeder's 22,272-AND / 116,246-gate circuit).
5. **Precomputed `pre_t` / `pre_e_t` Pipelining & Sklansky Prefix Adders:** Computing $pre_t = h_t + W_t + K_t$ and $pre_{e,t} = d_t + pre_t$ off the critical path (3 rounds early) and replacing the critical-path ripple chains with 32-bit Sklansky (1960) and Brent–Kung (1982) parallel-prefix adders breaks the `25 AD/round` ripple bottleneck caused by $\mathrm{ROTR}^{25}(e)$ down to `7.00 AD/round` (`AD = 448` fixed IV, `AD = 455` variable IV).

## I/O Bit Convention & Format

All `.slp` files follow the NIST `usnistgov/Circuits` straight-line program syntax (`OP OUT IN1 IN2`) and the uniform word-by-word LSB-first bit order of NIST `sha256-iv256+input512.slp`:
- `iv{w*32+b+1}` = bit `b` (LSB=0) of 32-bit word `H[w]` (`w = 0..7`, present in `IV256+Input512` circuits)
- `x{w*32+b+1}` = bit `b` (LSB=0) of 32-bit message word `M[w]` (`w = 0..15`)
- `y{w*32+b+1}` = bit `b` (LSB=0) of 32-bit output state word `H_out[w]` (`w = 0..7`)

## References

- **FIPS PUB 180-4** (2015), *Secure Hash Standard (SHS)*, `doi:10.6028/NIST.FIPS.180-4`.
- **NIST Circuit Complexity Project** (`usnistgov/Circuits`, Çalık, Peralta, Sönmez Turan et al.), `data/slp/sha/sha256-input512.slp` and `data/slp/sha/sha256-iv256+input512.slp`.
- **S. Goldfeder** (2015) / **M. Campanelli, R. Gennaro, S. Goldfeder & L. Nizzardo** (CCS 2017), optimized SHA-256 circuit (`22,272` AND, `91,780` XOR, `2,194` INV).
- **N. Smart et al.**, *Bristol Fashion MPC-Circuits* (`sha256.txt`: `22,573` AND, `110,644` XOR, `1,856` INV, `AD = 1,607`).
- **I. Rosenbaum** (IACR ePrint 2026/3158), *Exact multiplicative complexity of multi-operand addition and bit heaps* (Lean 4 verified).
- **J. Boyar & R. Peralta** (2005–2013), 1-AND full adder and Hamming-weight multiplicative complexity foundations.
- **J. Sklansky** (IRE Trans. EC, 1960); **R. P. Brent & H. T. Kung** (IEEE Trans. Comput., 1982); **T. Häner & M. Soeken** (arXiv:2006.03845, XAG multiplicative-depth reduction); **J. Posner** (`shachain-mpc`, `https://github.com/jesseposner/shachain-mpc`, `docs/fresh-look.md`, Sep 2026: carry-save + Sklansky SHA-256 deriving the `64 × 7 = 448` floor and self-reporting `AD = 457` at `55,304` ANDs and Brent–Kung `AD = 650` at `51,440` ANDs, without released gate lists).

## Reproducibility & Verification

```bash
sha256sum -c SHA256SUMS
python3 verify_sha256_circuits.py
```

## License

MIT License. See `LICENSE`.
