# Gravity during solar eclipses

**Does gravity change during a solar eclipse? We find no sign of it in 59 eclipses and 59 records from superconducting gravimeters around the world. Where the eclipse is visible, any effect is below about 0.04 µGal (95 % confidence), some 150 times smaller than the 6 to 7 µGal reported for the eclipse of 1997.**

![Gravity does not change during the eclipse](figures/eclipse.png)

*Left: the measured average, and what a 6 µGal double dip would look like after the same hourly filter. Right: the largest effect still possible for each test.*

One microgal (µGal) is about a billionth of the gravity we feel. In 1997, [Wang et al.](https://arxiv.org/abs/1003.4947) reported two dips of 6.0 ± 2.5 and 7.0 ± 2.7 µGal around the total eclipse at Mohe, China. The claim is still quoted, and texts from 2026 say that the effect appears at first and last contact, even far from the eclipse. Studies of single eclipses with better instruments found nothing. This project adds up many eclipses and many stations.

## Findings

| Main test | Eclipses | Station-eclipse pairs | Effect (µGal) | p | 95 % limit (µGal) |
|---|---|---|---|---|---|
| Bell: follows the covered part of the Sun | 48 | 192 | −0.011 ± 0.018 | 0.55 | 0.042 |
| Double dip at local first and last contact | 45 | 181 | −0.011 ± 0.014 | 0.42 | 0.033 |
| Double dip at global contacts, no local eclipse | 59 | 857 | −0.005 ± 0.005 | 0.32 | 0.012 |
| Bell, no local eclipse | 59 | 857 | −0.004 ± 0.005 | 0.44 | 0.011 |

- **Nothing in the other eight tests either**: a step, narrower and wider dips, large eclipses only, gravity shielding, and the Sun below the horizon. The smallest p is 0.09.
- **Each of the 181 pairs rules out a 6 µGal double dip on its own**, by more than 5 errors. At Wuhan, inside the path of the total eclipse of 22 July 2009, the double dip is −0.11 µGal with a noise of 0.3 to 0.5.
- **The method would see it.** Artificial dips of −6 µGal added to the data come back as −5.95 to −5.99. Artificial dips of −0.05 shift the result by −0.049 to −0.050.
- **A second check** with separate code and a simpler method agrees: in 32 eclipses, the hour around the maximum differs from ordinary new moons by −0.014 ± 0.008 µGal (p = 0.09), and the hours on both sides by −0.008 ± 0.007 (p = 0.23).

## How it works

Every solar eclipse happens at new moon, when tides are strong. A leftover of the tides could look like an eclipse effect. So each eclipse is compared with new moons **without** an eclipse, at the same station and the same time of day. The significance comes from 20,000 random draws of those ordinary new moons.

The shapes, the cuts and the four main tests were written down before looking at any eclipse.

## Find what you need

| You want | Go to |
|---|---|
| The 12 tests | [`results/summary.csv`](results/summary.csv) |
| Every station and eclipse, with contact times and measured double dip | [`results/pairs.csv`](results/pairs.csv) |

## Reproduce

```bash
pip install numpy scipy astropy matplotlib
python code/s0_download.py    # 29 MB
python code/s1_read.py
python code/s2_eclipses.py    # about 10 minutes
python code/s3_fit.py
python code/s4_stack.py
python code/figure.py
python code/second_check.py
```

## Earlier work

| Study | Eclipse | Result |
|---|---|---|
| Mäkinen 1990, absolute gravimeter | Finland, 1990 | nothing |
| [Ducarme et al. 1999](https://doi.org/10.1007/s001900050218), J. Geodesy 73, 53 | Mexico, 1991 | nothing |
| [Wang et al. 2000](https://arxiv.org/abs/1003.4947), PRD 62, 041101 | China, 1997 | dips of 6 and 7 µGal |
| Unnikrishnan et al. 2001, PRD 63, 062002 | China, 1997 | the dips are not gravity shielding |
| Mansinha et al. 2001; van Ruymbeke et al. 2003 | Europe, 1999 | nothing |
| [Wu et al. 2013](https://doi.org/10.6038/cjg20130306), with an author of the 1997 report | China, 2009 | no anomaly detected |
| Yao et al. 2013 | China, 2009 | nothing |

[Van Flandern and Yang](https://doi.org/10.1103/PhysRevD.67.022002) explained the 1997 dips by the air that moves when the Moon's shadow cools it; [Duif](https://arxiv.org/abs/gr-qc/0408023) reviews that and other explanations. Several of these papers were read only as abstracts or through reviews. We found no earlier study that adds up many eclipses and stations.

## Limits

- Independent work, not peer reviewed.
- **The data are hourly and smoothed over about 2 hours.** The limits hold for changes that last 15 minutes or more (0.06 µGal at 15 minutes). A pulse of a few minutes could escape. The one-minute data need a registration and were not used.
- The Mohe record of 1997 is not in the data. We test the claim in other eclipses, not that recording.
- Tides, air pressure and polar motion were removed by the author of the data set, so the limits also include what is left of the atmosphere.
- The file does not state its unit. We take nm/s², which matches the known yearly change at Djougou, Benin.
- Europe has more stations, so a few eclipses carry most of the weight where the Sun is visible: about 7 to 12 independent eclipses.
- This is about vertical gravity only. It says nothing about pendulums (the Allais effect).

## Cite and reuse

See [`CITATION.cff`](CITATION.cff). Please also cite the data: Luan, W. (2024), *Global superconducting gravimeter observation residual dataset*, [doi:10.5281/zenodo.14545565](https://doi.org/10.5281/zenodo.14545565), CC BY 4.0, built from the [IGETS](http://igets.u-strasbg.fr/) network. Code under the [MIT licence](LICENSE).
