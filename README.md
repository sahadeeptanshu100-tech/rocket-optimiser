# Do the best parts make the best rocket?

A flight simulator for small hobby rockets, and a study that uses it to ask one question: if you test every part on its own and combine the winners, do you get the best rocket?

**No.** With the same 10.8 g of propellant, the stacked winners reached 510 m and the best parts-list combination reached 602 m. The final design, with freely chosen sizes, reached 655 m.

![Six rockets](figures/cad_six_rockets.png)

All results are simulated. Nothing here has been built or flown.

## Main findings

- Stacking the winners lost 10% of height with an A motor and up to 46% with a D motor, compared with a joint search.
- The main cause was the stability margin that all parts share. With the stability rule off, the C-motor gap fell from 18% to 1.3%.
- Keeping each improvement before testing the next came within 3% of the best parts-list design, using 95 simulations instead of 5.6 million.
- Fin material changed height by 20% when tested alone, but by 1.4% once the other sizes were re-chosen.

The full write-up is in [PAPER.md](PAPER.md).

## Run it

```bash
pip install -r requirements.txt
python -m pytest tests                      # checks the simulator
python scripts/run_all.py rest continuous   # main experiments, about 10 minutes on 2 cores
python scripts/run_all.py factorial         # all 5.6 million designs, about 10 minutes
python scripts/robustness.py                # 2,000 random launches per rocket
python scripts/figures.py                   # redraws the figures
```

Fly your own design:

```python
from rocketsim import *

design = {**BASELINE, "Body bore (mm)": 18.4, "Fin edge": "Airfoil"}
out = simulate(to_vector(design), world(), *load_motor("C6-BP"))
print(f"{out[OUT['apogee']]:.0f} m, stability margin {out[OUT['margin']]:.2f} diameters")
```

## What is here

| Folder | Contents |
| --- | --- |
| `rocketsim/` | The simulator: mass, drag, stability, fin flutter, flight and design search |
| `data/motors.json` | Published thrust curves for five certified 18 mm motors |
| `scripts/` | Every experiment and figure |
| `results/` | The numbers behind the paper, as CSV and JSON. `main_designs.json` is an input: the six rockets, set by hand |
| `cad/` | STEP files of the six rockets, with the editable CAD text files in `cad/source/` |
| `crosscheck/` | Runs the same rockets in two independent open-source programs |
| `tests/` | Checks against exact solutions and an independent solver |

## Before anyone builds one

These are study models. Have an experienced rocketeer check a design first, use only certified factory-made motors, and launch only at a supervised site with the permissions your country requires. The final design's fins sit below the tail and may break on landing.

## Credits

Project by Deeptanshu. An AI assistant (Claude) wrote the code, ran the simulations, made the CAD models and drafted the paper. Drag methods follow the OpenRocket technical documentation. Thrust curves come from the open motor database that ships with OpenRocket. The code, results, CAD files and paper are under the MIT licence.

The thrust curves in `data/motors.json` are third-party data and are not covered by that licence. They were read from the database bundled with [OpenRocket](https://openrocket.info), which takes its motor data from [ThrustCurve.org](https://www.thrustcurve.org). OpenRocket itself is GPL software and is not included here; `crosscheck/` needs your own copy. This project is not affiliated with OpenRocket, RocketPy or any motor maker.
