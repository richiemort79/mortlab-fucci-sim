# Fucci cell cycle simulator

**[▶ Open the simulator](https://richiemort79.github.io/mortlab-fucci-sim/)**: it runs in your browser, with nothing to install.

An interactive, agent-based model of a culture of Fucci-labelled cells. Cells migrate, grow, divide and stop
dividing when crowded, and each one shows the colours it would have under the Fucci reporter you pick.
Change the cell cycle, motility or seeding while it runs and watch the culture, the phase fractions and
the cycle-time distribution respond. You can also export single-cell tracks with reporter intensities to test
an analysis pipeline against ground truth.

Built by [The Mort Lab](https://wp.lancs.ac.uk/mortlab/) at Lancaster University.

![The simulator: a growing colony of Fucci(CA) cells, with controls, reporter channels and live population, phase and cycle-time charts](docs/screenshot.png)

> **Research software: use at your own risk.** Read *About the model* on the page for the model, its assumptions and its limits before relying on the results.

## What it's for
- **Teaching and outreach:** see why Fucci cells are red, yellow or green, how that maps to cell cycle phase, and why the colour mix of a culture changes as it becomes confluent.
- **Choosing a reporter:** compare Fucci(SA), Fucci(CA), the histone-tagged versions, Qucci and Arl13b-Fucci(SA) on the same simulated culture.
- **Planning imaging:** check how phase durations, cycle-time variability, motility and density affect what you would see in a time-lapse.
- **Testing analysis:** export tracks in the [Fucci_Tools](https://github.com/richiemort79/fucci_tools) format, with known lineages, phases and noise, and run them through your own pipeline.

## Using it
- **Play / Pause** (space bar) and **Reset** (restarts with the initial conditions; changing one of them restarts too). Click the image to add a cell.
- **Controls:** the left-hand panel sets playback speed, reporter, phase durations and motility. The panels below the image set mechanics and contact inhibition, dispersal after division, seeding and track recording.
- **Channels:** the bar under the image works like a multichannel confocal image. Toggle each channel (keys **1–3**) and the cytoplasm (**B**), switch between Colour and Grey, or open a **Split** montage (**S**) of each channel next to the merge.
- **Charts:** population (dashed: uninhibited exponential growth), phase fractions (dashed: theoretical stable fractions) and the measured cycle-time histogram against theory. The small trace under the controls shows each reporter through one average cycle.
- **Pause at confluence:** by default the run pauses once the dish is covered and growth has stopped (press Play to carry on), so it does not use CPU for nothing.
- **About the model**, under the simulator, gives every rule with its equations.

### Reporters
| key | reporter | what you see |
|---|---|---|
| `sa` | Fucci(SA) | G1 red (dim in early G1), G1/S yellow, S/G2/M green |
| `h2bsa` | H2B-Fucci(SA) | as Fucci(SA), plus H2B-Cerulean in all nuclei (follows DNA content, bright in M as chromatin condenses) |
| `ca` | Fucci(CA) | G1 red (from birth), S green, G2/M yellow |
| `h1ca` | H1.0-Fucci(CA) | as Fucci(CA), plus H1.0-Cerulean in all nuclei, as in the FuChi chicken |
| `qucci` | Qucci | as Fucci(CA), plus p27K⁻-Cerulean: pink in mid-G1 (peak at half the G0 level), white in G0 (needs contact inhibition on) |
| `arl` | Arl13b-Fucci(SA) | as Fucci(SA), plus an Arl13b-Cerulean primary cilium that appears in late G1, lengthens through S/G2 and is resorbed at mitosis (timing and length fitted to tracked cells); exports include the cilium length |

### Sharing a set-up
Every control can be set from the URL, so you can link to a particular scenario, e.g.

- `?reporter=qucci&layout=confluent`: quiescence in a near-confluent dish
- `?reporter=ca&layout=wound&hurst=0.8&D=100`: wound closure by persistent, fast cells
- `?reporter=h2bsa&split=1`: split-channel view

| parameter | control | parameter | control |
|---|---|---|---|
| `reporter` | reporter key (above) | `layout` | `uniform`, `colony`, `confluent`, `wound` |
| `T0` `T1` `T2` `T3` | G1, G1/S, S, G2/M duration (h) | `N0` | initial cells |
| `D` | motility coefficient (µm²/h) | `sync` | `async` or `sync` (all start in G1) |
| `hurst` | Hurst exponent (persistence) | `scratchW` | wound gap width (µm) |
| `align` | neighbour alignment (/h) | `boundary` | `periodic`, `wall`, `reflect`, `channel` |
| `burstT` `burstV` | post-division run: duration (h), extra speed (µm/h) | `R` | cell radius at division (µm) |
| `ci` | contact inhibition (`1`/`0`) | `conf` | arrest at local confluence (%) |
| `tArrest` | time to arrest when crowded (h) | `rPoint` | restriction point (% through G1) |
| `autoPause` | pause at confluence (`1`/`0`) | `speedIdx` | playback speed step (0–6: 0.25, 0.5, 1, 2, 3, 5, 10 h/s) |
| `record` | start recording tracks (`1`) | `split` | split-channel view (`1`) |

## Exporting tracks for Fucci_Tools
Tick **Record tracks**, let the simulation run, then click **Download Fucci_Tools table**. The file is a results table
in the [Fucci_Tools](https://github.com/richiemort79/fucci_tools) format (`Image_ID, Track, Mother?, Frame, X, Y, Ch1–Ch4_Mean`),
so it opens in [Fucci_Tools](https://github.com/richiemort79/fucci_tools) and in the [Fucci analysis page](https://richiemort79.github.io/mortlab-fucci-analysis/),
which reads the frame interval and reporter from the file's `Image_ID` (`FucciSim_<reporter>_<interval>min`).
**Open in the analysis page** skips the download and opens the recorded tracks there in a new tab.

- **Lineages:** a set number of mother cells (default 50) are chosen at random when recording starts, and any cell you click in is added. A mother is track `N` (`Mother?` = 1). Its daughters are `Na` and `Nb`, then `Naa`, `Nab` and so on (`Mother?` = 0).
- **Frames** are taken every frame interval (default 20 min). **X/Y** are in pixels at 1 µm/px, kept continuous across periodic edges.
- **Channels** follow the Fucci_Tools profile order: Ch1 cyan (Cerulean, where the reporter has a nuclear one), Ch2 green (hGem), Ch3 red (hCdt1), Ch4 brightfield. Each value is a camera offset (30) plus 1000 × the reporter level, plus adjustable measurement noise.
- **Cilia:** Arl13b-Fucci(SA) exports add the Fucci_Tools `Length` column, the cilium length in µm (0 when there is none).
- Intensities are calculated when you download, using the reporter selected at that moment, so one run can be exported for several reporters.

## The model in brief
- **Cell cycle:** four phases (G1, G1/S, S, G2/M), each split into about one exponentially timed stage per hour, following the multi-stage model of Yates, Ford & Mort (2017). Phase durations are Erlang-distributed, which is much closer to measured cycle-time variability than a single exponential.
- **Motility:** fractional Brownian motion with adjustable persistence (Hurst exponent), cells crawling preferentially along their long axis and aligning with touching neighbours.
- **Dispersal after division:** for the first hours after birth, sisters make fast, persistent runs away from each other, as in Riddell et al. (2023).
- **Growth and mechanics:** cells grow from half to full area through the cycle and push apart on overlap. Growth stalls under compression, so cells in a packed sheet get smaller with each division (Puliafito et al. 2012).
- **Contact inhibition:** a crowded G1 cell, or one unable to grow, cannot pass the restriction point and enters G0. It resumes when it has space again, as in the space-dependent G1–S checkpoint of Streichan et al. (2014).
- **Reporters:** each Fucci probe follows synthesis–degradation kinetics, with degradation set by the E3 ligase active in each part of the cycle (Sakaue-Sawano et al. 2017; Sudderick et al. 2026).
- **Theory overlays:** the Malthusian growth rate, stable phase fractions and cycle-time density of the multi-stage model, for comparison with the simulation.

## Running it locally
It is plain HTML, CSS and JavaScript with no build step or dependencies (`index.html`, `style.css`, `abm.js`).
Clone the repository and open `index.html` in a browser, or serve the folder, e.g. `python3 -m http.server`.
The live version is published from `main` with GitHub Pages.

## Citing
If you use the simulator in teaching or research, please cite the multi-stage cell cycle model it is built on
(Yates, Ford & Mort 2017) and link to this repository. Questions and suggestions are welcome through
[GitHub issues](https://github.com/richiemort79/mortlab-fucci-sim/issues).

## References
Yates CA, Ford MJ, Mort RL (2017). A multi-stage representation of cell proliferation as a Markov process. *Bull Math Biol* 79:2905–2928. [doi:10.1007/s11538-017-0356-4](https://doi.org/10.1007/s11538-017-0356-4)

Ford MJ, Yeyati PL, Mali GR, et al., Mill P, Mort RL (2018). A cell/cilia cycle biosensor for single-cell kinetics reveals persistence of cilia after G1/S transition is a general property in cells and mice. *Dev Cell* 47:509–523. [doi:10.1016/j.devcel.2018.10.027](https://doi.org/10.1016/j.devcel.2018.10.027)

Puliafito A, Hufnagel L, Neveu P, et al., Shraiman BI (2012). Collective and single cell behavior in epithelial contact inhibition. *Proc Natl Acad Sci USA* 109:739–744. [doi:10.1073/pnas.1007809109](https://doi.org/10.1073/pnas.1007809109)

Riddell J, Noureen SR, Sedda L, et al., Yates CA, Mort RL, Headon DJ (2023). Rapid mechanosensitive migration and dispersal of newly divided mesenchymal cells aid their recruitment into dermal condensates. *PLoS Biol* 21:e3002316. [doi:10.1371/journal.pbio.3002316](https://doi.org/10.1371/journal.pbio.3002316)

Sakaue-Sawano A, Yo M, Komatsu N, et al., Miyawaki A (2017). Genetically encoded tools for optical dissection of the mammalian cell cycle. *Mol Cell* 68:626–640. [doi:10.1016/j.molcel.2017.10.001](https://doi.org/10.1016/j.molcel.2017.10.001)

Streichan SJ, Hoerner CR, Schneidt T, Holzer D, Hufnagel L (2014). Spatial constraints control cell proliferation in tissues. *Proc Natl Acad Sci USA* 111:5586–5591. [doi:10.1073/pnas.1323016111](https://doi.org/10.1073/pnas.1323016111)

Sudderick ZR, Briggs T, et al., Mort RL, Glover JD (2026). FuChi is a cell cycle biosensor for tracking cell cycle dynamics during avian development. *PLoS Biol* 24:e3004036. [doi:10.1371/journal.pbio.3004036](https://doi.org/10.1371/journal.pbio.3004036)

## Licence
MIT. See [LICENSE](LICENSE).
