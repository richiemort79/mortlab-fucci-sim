# Fucci cell cycle simulator – The Mort Lab

Interactive, in-browser agent-based model of Fucci-labelled fibroblasts that migrate and proliferate.
It uses the same header, nav and footer as the Mort Lab WordPress site and the
[gallery](https://richiemort79.github.io/mortlab-gallery/).

Plain HTML/JS with no build step or dependencies: `index.html`, `style.css`, `abm.js`.

## Reporters
Pick a reporter from the dropdown, or link straight to one with `?reporter=`:

| key | reporter | colours |
|---|---|---|
| `sa` | Fucci(SA) / Fucci2a | G1 red (dim in early G1), G1/S yellow, S/G2/M green |
| `h2bsa` | H2B-Fucci(SA) | as Fucci(SA), plus H2B-Cerulean in all nuclei (tracks DNA content, bright in M as chromatin condenses) |
| `ca` | Fucci(CA) | G1 red, S green, G2/M yellow |
| `h1ca` | H1.0-Fucci(CA) | as Fucci(CA), plus H1.0-Cerulean in all nuclei (tracks DNA content, bright in M as chromatin condenses) |
| `qucci` | Qucci | as Fucci(CA), plus a pink tint in mid-G1 (small p27 peak) and G0 white (p27K⁻-Cerulean); needs contact inhibition on |
| `arl` | Arl13b-Fucci2a | as Fucci2a, plus an Arl13b-Cerulean primary cilium, assembled in G1 and persisting through S/G2 until it is resorbed just before M (Ford et al. 2018) |

The channel bar under the image works like a multichannel confocal image. You can toggle each channel (keys 1–3) and the cytoplasm (B), switch between Colour and Grey display, or open a **Split** montage (key S, or `?split=1`) that shows each channel in its own panel next to the merge.

Example: `https://richiemort79.github.io/mortlab-fucci-sim/?reporter=qucci`. Any control can be set the same way, e.g. `?reporter=ca&layout=wound&hurst=0.8&D=100`.

## Model summary
- **Cycle:** four phases (G1, G1/S, S, G2/M), each following the multi-stage model of Yates, Ford & Mort (2017). Phase *p* (mean duration *T_p*) is split into *K_p* exponential steps, each with rate *K_p/T_p*, where *K_p* = *T_p* in hours, rounded (10 h gives K = 10). Each phase duration is therefore Erlang-distributed.
- **Motility:** fractional Brownian motion with MSD = 4D·t^(2H). The Hurst exponent H sets persistence (0.5 Brownian, > 0.5 persistent, < 0.5 anti-persistent). It's approximated by a fitted mix of white noise and Ornstein–Uhlenbeck processes (timescales 0.1–300 h), so the MSD exponent is accurate to about ±0.02 for H = 0.1–0.95 over 0.05–150 h. Cells also repel each other on overlap.
- **Shape and alignment:** each cell is mechanically a disc but is drawn as an ellipse of equal area. The aspect ratio is about 2.5 when sparse, about 1.6 when locally confluent, and round in late G2/M. The long axis aligns nematically with touching neighbours (adjustable strength) and with the direction of travel. Cells move preferentially along their long axis (total MSD unchanged) and divide along it. Sister cells start with opposite motility memory, so they move apart.
- **Boundary:** periodic (default; the field of view is a patch of a larger culture), well edge (cells stop and turn back in a random inward direction) reflecting (mirror bounce), or periodic top/bottom with walls left/right (used for the wound assay).
- **Seeding:** uniform, central colony (default), near-confluent, or wound healing (near-confluent sheets at the left and right edges with an adjustable gap).
- **Growth:** radius grows from R/√2 at birth to R at division, so area doubles and each division halves it. Growth stalls while a cell is compressed, so packed sheets get smaller cells rather than overlapping ones.
- **Contact inhibition:** a G1 cell is crowded if local confluence (cell-covered fraction within 3 radii) is above a threshold (default 75%), or if it has been unable to grow. Before the restriction point, crowded cells enter G0 at rate 1/t_arrest. No crowded cell can pass the restriction point. Arrested cells resume (also at rate 1/t_arrest) once they have space.
- **Theory overlays:** growth rate λ from 2∏(r/(r+λ))^k = 1, the stable phase fractions, and the cycle-time pdf.
- Each reporter maps (phase, progress, G0) to fluorophore intensities, which are drawn as additive channels.

## References
Yates CA, Ford MJ, Mort RL (2017). A multi-stage representation of cell proliferation as a Markov process.
*Bull Math Biol* 79:2905–2928. [doi:10.1007/s11538-017-0356-4](https://doi.org/10.1007/s11538-017-0356-4)

Ford MJ, Yeyati PL, Mali GR, et al., Mill P, Mort RL (2018). A cell/cilia cycle biosensor for single-cell kinetics reveals persistence of cilia after G1/S transition is a general property in cells and mice. *Dev Cell* 47:509–523. [doi:10.1016/j.devcel.2018.10.027](https://doi.org/10.1016/j.devcel.2018.10.027)

Sakaue-Sawano A, Yo M, Komatsu N, et al., Miyawaki A (2017). Genetically encoded tools for optical dissection of the mammalian cell cycle. *Mol Cell* 68:626–640. [doi:10.1016/j.molcel.2017.10.001](https://doi.org/10.1016/j.molcel.2017.10.001)

Sudderick ZR, Briggs T, et al., Mort RL, Glover JD (2026). FuChi is a cell cycle biosensor for tracking cell cycle dynamics during avian development. *PLoS Biol* 24:e3004036. [doi:10.1371/journal.pbio.3004036](https://doi.org/10.1371/journal.pbio.3004036)

## Deploy to GitHub Pages
```bash
git init && git add . && git commit -m "Fucci simulator"
git branch -M main
git remote add origin git@github.com:richiemort79/mortlab-fucci-sim.git
git push -u origin main
```
Then go to Settings → Pages and deploy from `main` / `(root)`.
