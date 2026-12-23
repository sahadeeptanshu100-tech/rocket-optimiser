# Do the best parts make the best rocket?

Deeptanshu · Dec 23, 2026

## Abstract

Choosing each rocket part by testing it alone, then combining the winners, gives a rocket that flies well below the best possible. This study simulated 14 design choices for a small hobby rocket with one fixed, certified 18 mm C-class motor. The purpose-written simulator was checked against two independent programs.

On a parts list of 5.6 million combinations, the stacked winners reached 510 m and the best combination reached 602 m. The loss grew from 10% with an A motor to 46% with a D motor. From random starting designs, stacking gave an unstable rocket about half the time.

Most of the loss came from stability, which all the parts share. Without the stability rule, the gap with the C motor fell from 18% to 1.3%. Fin material changed height by 20% when tested alone, but by only 1.4% once the other sizes were re-chosen to suit it. The final design reached 655 m, 2.4 times the baseline height on the same fuel. These are simulated results, and no rocket has been built or flown.

## Introduction

A small rocket gains height by shedding drag and carrying the right mass. Builders choose a tube, fins, a nose, a finish and a way to guide the launch, usually by testing one part at a time and keeping each winner. This study asks whether that habit works: **does a rocket made of the individual winners fly higher than one whose parts were chosen together?**

Most earlier studies compare parts rather than combinations of choices.

- **Shape.** Abdullah et al. (2025) tested nine nose and fin pairings on a sounding rocket and ranked an ogive nose with trapezoidal fins first. Pektaş et al. (2019) compared fin shapes for height and stability. Bunkley et al. (2022) used designed experiments on fins and preferred three clipped-delta fins.
- **Material.** Al and Myderrizi (2025) swapped nose and body materials on one rocket design. Lighter bodies flew higher, and aluminium was rejected for its weight.
- **Optimisation.** Barbosa and Guimarães (2012) optimised sounding-rocket fins across several disciplines at once. Della Monica and Bernardini (2025) optimised the external shape of a sounding rocket with fluid simulation.
- **Flight evidence.** Schrum and Crosby (2025) evolved model rockets in software and flew twelve of them. Five landed within 10 m of their predicted height, and three spun out of control.

Statisticians have long warned that changing one factor at a time misses interactions (Czitrom, 1999). Frey and Wang (2006) showed that an *adaptive* version, which keeps each improvement before testing the next, can still work well. The search for this paper found no study that measures what these strategies cost a hobby rocket designer. It was a short search of a few databases, so related work may exist.

## Method

### The rocket and its fuel

Every rocket carries the same load: an 8 g altimeter, a 7 g parachute with wadding and 1.5 g of glue. The main tests use one certified, factory-made 18 mm C-class black powder motor with 10.8 g of propellant. Fuel is therefore fixed, and peak height per gram of propellant ranks rockets exactly as peak height does. Four other certified motors, A to D class, test whether the result holds elsewhere.

### The simulator

The study uses a purpose-written Python simulator. For each design it:

1. adds up the mass and balance point from the parts’ sizes and densities
2. finds the centre of pressure with the Barrowman (1967) method
3. builds drag from skin friction, nose, fin edges, base, boat-tail and launch lug, following Niskanen (2013)
4. thickens the fins until their predicted flutter speed (Martin, 1958) is at least 1.5 times top speed
5. flies the rocket with a fourth-order Runge–Kutta method through a standard atmosphere

The vertical equation of motion is:

$$
m(t)\,\frac{dv}{dt} = T(t) - \tfrac{1}{2}\,\rho(z)\,v^2\,C_D(v)\,A - m(t)\,g
$$

A design counts as flyable only if its stability margin is at least 1.5 body diameters at launch and it leaves the 1 m guide at 13 m/s or faster. Schrum and Crosby’s failed flights included rockets with margins near 1.0, which is why the limit sits above that.

### The design choices

| Choice | Options | Baseline |
| --- | --- | --- |
| Tube material | Kraft paper, printed PLA, fibreglass, carbon fibre | Kraft paper |
| Fin material | Balsa, basswood, printed PLA, fibreglass, carbon fibre | Balsa |
| Nose shape | Cone, ogive, ellipsoid, von Kármán | Ogive |
| Nose length | 2, 3 or 5 diameters | 3 |
| Body bore | 18.4, 21.0 or 24.1 mm | 24.1 mm |
| Fin count | 3 or 4 | 3 |
| Fin span | 20, 30 or 40 mm | 40 mm |
| Fin planform | Rectangular, clipped delta, swept | Clipped delta |
| Fin edge | Square, rounded, airfoil | Square |
| Finish | Bare, one coat, sanded paint, polished | One coat |
| Boat-tail | None or 25 mm | None |
| Launch guide | Lug or tower | Lug |
| Nose ballast | 0, 8 or 16 g | 0 g |
| Body extension | 0, 60 or 120 mm | 60 mm |

Each material is used at its thinnest practical gauge, so a dense material can still make a light part. Densities and stiffnesses are typical values. Metals are left out because the model rocket safety code allows only light, non-metal airframes (National Association of Rocketry).

### The strategies compared

- **One at a time:** change each choice alone from the baseline and record the best flyable option.
- **Stacked winners:** combine all of those best options in one rocket.
- **Step by step:** go through the choices in order, keeping each improvement before testing the next.
- **Joint search:** find the best combination. For the C motor, all 5,598,720 combinations were flown. The other motors used 1,500 random starts of the step-by-step search, polished by paired changes.
- **Free sizes:** let sizes vary continuously with differential evolution (Storn and Price, 1997). Each fin keeps at least a 30 mm glue line, because short attachments broke in Schrum and Crosby’s flights.

Three further tests check the result. The first repeats the comparison from 1,000 random starting designs, and the second repeats it under 200 random sets of modelling assumptions. The third flies the main rockets in 2,000 random launches with wind up to 8 m/s. Sobol (2001) indices show how much of the height variation comes from interactions.

## Checking the simulator

The simulator ranks rockets almost exactly as an established program does, and predicts slightly lower heights (Figure 1).

![Two scatter plots of peak height from this simulator against two independent programs, with points close to the line of equality](figures/fig1_crosscheck.png)

Figure 1. Peak heights from this simulator against (a) a component-drag program, 16 rockets, and (b) a six-degree-of-freedom program given the same drag, 6 rockets.

- **Known answers.** With drag switched off it reproduces the rocket equation to within 0.2%. An independent high-accuracy solver gives the same height to within 0.05 m.
- **Component-drag program** (OpenRocket, open source). Across 16 rockets, this simulator’s heights were on average 4.3% lower, with a range of 0.4% to 7.0%. The rank correlation was 0.994. Masses agreed within 2.5% and centres of pressure within 0.4 mm.
- **Six-degree-of-freedom program** (RocketPy; Ceotto et al., 2021). Given the same drag, heights agreed within 0.23% and stability margins to three decimal places.

Most of the 4.3% gap has one cause. The reference program bases fin friction on the length of the whole rocket, whereas this simulator uses the fin’s own chord, which gives more drag. Switching to the reference method cut the average gap to 0.7%.

This agreement shows that the equations are solved consistently. It does not show that real flights would match, because no rocket was flown.

## Results

### One change at a time: fin edges matter most, tube material barely matters

Shaping square fin edges into an airfoil added 93 m to the 276 m baseline, the largest gain of any single change (Figure 2). Carbon fibre fins added 55 m, a swept planform 22 m and a polished finish 19 m.

Two popular upgrades did little. No tube material beat plain kraft paper, although carbon fibre and fibreglass came within 2 m of it. Nose shape changed the height by less than 2 m. Smaller fins looked promising, up to 105 m higher, but were rejected because the baseline rocket became unstable with them.

![Dot plot of the change in peak height for each option of 14 design choices, with airfoil fin edges giving the largest stable gain of 93 metres](figures/fig2_one_at_a_time.png)

Figure 2. Change in peak height when one choice is changed from the baseline. Open circles fall below the stability limit and were not allowed to win.

### Stacking the winners is not the best rocket

The stacked rocket reached 510 m. The best of all 5.6 million combinations reached 602 m, or 18% higher on the same fuel (Figure 3). That best rocket has **balsa fins, the lowest-ranked fin material in the one-at-a-time test**.

The gap grew with motor power, from 10% with an A motor to 46% with a D motor. From 1,000 random starting designs, stacking produced an unstable rocket 49% of the time. Step by step did far better: it was always flyable, reached a median of 588 m, and matched or beat the stacked rocket in 97% of the cases where the stacked one was stable.

The result did not depend on one set of assumptions. In the 185 of 200 altered models where the baseline was flyable, the joint design beat the stacked one every time. The median gain was 13%, and 95% of cases fell between 8% and 21%.

![Bar chart of extra height over stacking for five motors, and a histogram of heights reached from 1000 random starting designs](figures/fig3_stacking.png)

Figure 3. (a) Extra height over the stacked rocket for five certified motors: A to C are black powder and the two D motors are composite. (b) Heights reached from 1,000 random starting designs with the C motor. The 494 unstable stacked rockets are not drawn.

### The cause is shared stability

Height effects were close to additive. Taken separately, the 14 choices explain nearly all the variation in height, and only fin edge shows a clear interaction (Figure 4a). Height interactions alone therefore cannot explain an 18% loss.

Removing the stability rule shows the real cause. With the rule off, the C-motor gap fell from 18% to 1.3% (Figure 4b). Small fins fail when tested alone on a wide body, yet work on a slim one. A one-at-a-time test rejects them before the slim body arrives. With D motors, 11% to 15% remained, so other interactions matter more at high speed.

![Sensitivity of height to each choice, and the gap between joint search and stacking with the stability rule on and off](figures/fig4_sensitivity.png)

Figure 4. (a) Share of the variation in height due to each choice, with the stability rule ignored; lines are 95% intervals. (b) Extra height from joint search with the stability rule on and off.

### Fin material hardly matters once sizes are right

| Fin material | Gain when changed alone | Best height with free sizes |
| --- | --- | --- |
| Balsa | baseline | 653 m |
| Basswood | +22 m | 657 m |
| Printed PLA | just below the stability limit | 650 m |
| Fibreglass | just below the stability limit | 656 m |
| Carbon fibre | +55 m | 659 m |

Changed alone, fin material moved the height by up to 20%. With every other size re-chosen to suit it, the spread shrank to 1.4%. A basswood-finned rocket gives up only 2 m to a carbon fibre one.

### The final rocket

Letting sizes vary freely raised the best height to 660 m, and four separate searches agreed within 0.2 m. The final design rounds that result to buildable sizes and adds 1.5 g of nose ballast for extra stability margin. Figure 5 shows it beside the other five.

| Rocket | Main features | Launch mass (g) | Peak height (m) | Height per gram of propellant (m/g) |
| --- | --- | --- | --- | --- |
| A Card kit | Kraft tube, square balsa fins | 53.4 | 276 | 25.5 |
| B All printed | PLA tube and four PLA fins | 75.2 | 276 | 25.6 |
| C Carbon boat-tail | Carbon tube and fins, tapered tail | 71.3 | 388 | 35.9 |
| D Slim fibreglass | Narrow tube, cone nose | 57.3 | 458 | 42.4 |
| E Stacked winners | Best level of every single test | 55.1 | 510 | 47.2 |
| **F Final** | Narrow kraft tube, small swept carbon fins | 49.5 | **655** | **60.6** |

![CAD models of the six rockets side by side on a labelled stand](figures/cad_six_rockets.png)

Figure 5. CAD models of the six rockets, drawn to the same scale.

The final rocket is 246 mm long and 19.1 mm wide. Its three fins are 0.71 mm thick, with a 30 mm root, a 6 mm tip and a 25 mm span. They are swept back 30 mm and have airfoil edges. It uses a polished finish and a tower launch, and has a stability margin of 1.63 diameters.

It flies 2.4 times as high as the card kit and 28% higher than the stacked rocket on the same 10.8 g of propellant. The independent component-drag program agrees on the order, with a 22% advantage. In 2,000 random launches it beat the stacked rocket every time under matched conditions, with 90% of flights between 597 m and 696 m (Figure 6).

![Height against time for six rockets, and the spread of peak heights over 2000 random launches](figures/fig5_flights.png)

Figure 6. (a) Simulated flights in still air. (b) Peak heights in 2,000 random launches with varied wind, drag, mass, thrust and launch angle: dot, median; bar, middle half; line, middle 90%.

## Discussion

**Advice for builders.** Test one change at a time, but keep each improvement before testing the next. That took 95 simulations here instead of 5.6 million and came within 3% of the best parts-list design. When a change fails only on stability, test it again after the body is slimmer. Spend effort on fin edges, fin size and finish before paying for carbon fibre.

**Links to earlier work.** The strong effect of fins agrees with Bunkley et al. and Pektaş et al. The advantage of the step-by-step method matches Frey and Wang’s finding for adaptive experiments. Material rankings such as Al and Myderrizi’s hold for the design they tested, and this study suggests such rankings can change when the rest of the rocket changes.

### Limits

- **No flight data.** Schrum and Crosby found that only five of twelve model rockets flew within 10 m of prediction. Real heights here could differ by much more than the simulated differences between similar designs.
- **Nose drag is simplified.** The model gives smooth nose shapes no pressure drag at low speed. Their near-equal results partly reflect that assumption.
- **D-motor results are less certain.** Those rockets reached 0.8 to 0.87 times the speed of sound, where the drag model starts to break down.
- **The final rocket is a specialist.** Its fins sweep 6 mm below the tube, so they may break on landing. At more than 600 m a rocket this small is also hard to see.
- **Material data are typical values.** Real sheets, paint and glue vary, and coating weights were assumed.
- **Flutter speed is an estimate.** The formula is a preliminary design rule, not a test.

## Conclusion

The best parts, chosen separately, did not make the best rocket. Parts compete for a shared stability margin, so a part’s worth depends on what surrounds it. Keeping each improvement before testing the next recovered most of the lost height for very little extra work. The next step is to weigh and test printed parts, then fly the card kit, the stacked rocket and the final rocket at a supervised launch.

### Data, code and AI use

The simulator, results, figures and CAD files are in the project repository. An AI assistant (Claude) wrote the code, ran the simulations, made the CAD models and drafted this paper.

## References

1. Abdullah, A., Zulkafli, M. F., Abdul Halim, M. A., Thanneermalai, R. A. and Basuno, B. (2025). Aerodynamic optimization and thermal deformation effects on mid-altitude sounding rockets. *Dynamics*, 5(3), 28. [doi:10.3390/dynamics5030028](https://doi.org/10.3390/dynamics5030028)
2. Al, A. C. and Myderrizi, I. (2025). Evaluation of the effects of nose and body different materials on flight performance in model rockets (in Turkish). *Journal of Polytechnic*, 28(5), 1297–1309. [doi:10.2339/politeknik.1527446](https://doi.org/10.2339/politeknik.1527446)
3. Barbosa, A. N. and Guimarães, L. N. F. (2012). Multidisciplinary design optimization of sounding rocket fins shape using a tool called MDO-SONDA. *Journal of Aerospace Technology and Management*, 4(4), 431–442. [doi:10.5028/jatm.2012.04044412](https://doi.org/10.5028/jatm.2012.04044412)
4. Barrowman, J. S. (1967). *The practical calculation of the aerodynamic characteristics of slender finned vehicles*. Master’s thesis, Catholic University of America. [NASA 20010047838](https://ntrs.nasa.gov/citations/20010047838)
5. Bunkley, J. A., Caballes, M. J. L. O., Ajuwon, M. and Chen, G. (2022). Design analysis of rocket tail fins aimed at higher apogee by computer simulation. *ASEE Middle Atlantic Section Conference*. [ASEE 40047](https://peer.asee.org/40047)
6. Ceotto, G. H., Schmitt, R. N., Alves, G. F., Pezente, L. A. and Carmo, B. S. (2021). RocketPy: Six degree-of-freedom rocket trajectory simulator. *Journal of Aerospace Engineering*. [doi:10.1061/(ASCE)AS.1943-5525.0001331](https://doi.org/10.1061/%28ASCE%29AS.1943-5525.0001331)
7. Czitrom, V. (1999). One-factor-at-a-time versus designed experiments. *The American Statistician*. [doi:10.1080/00031305.1999.10474445](https://doi.org/10.1080/00031305.1999.10474445)
8. Della Monica, M. and Bernardini, M. (2025). Strategies for CFD investigation and optimization of the external aerodynamics of a sounding rocket. *Aerotecnica Missili & Spazio*. [doi:10.1007/s42496-025-00299-9](https://doi.org/10.1007/s42496-025-00299-9)
9. Frey, D. D. and Wang, H. (2006). Adaptive one-factor-at-a-time experimentation and expected value of improvement. *Technometrics*. [doi:10.1198/004017006000000075](https://doi.org/10.1198/004017006000000075)
10. Martin, D. J. (1958). *Summary of flutter experiences as a guide to the preliminary design of lifting surfaces on missiles*. NACA TN 4197. [NASA 19930085030](https://ntrs.nasa.gov/citations/19930085030)
11. National Association of Rocketry. *Model rocket safety code*. [nar.org](https://nar.org/ModelRocketSafetyCode)
12. Niskanen, S. (2013). *OpenRocket technical documentation*, for version 13.05. [openrocket.info](https://openrocket.info/documentation.html)
13. Pektaş, A., Hacıabdullahoğlu, Ü., Ejder, N., Demircan, Z. and Tola, C. (2019). Effects of different fin shapes on apogee and stability of model rockets. *9th International Conference on Recent Advances in Space Technologies*. [doi:10.1109/RAST.2019.8767439](https://doi.org/10.1109/RAST.2019.8767439)
14. Schrum, J. and Crosby, C. (2025). A quality diversity approach to evolving model rockets. *GECCO ‘25*. [doi:10.1145/3712256.3726338](https://doi.org/10.1145/3712256.3726338)
15. Sobol, I. M. (2001). Global sensitivity indices for nonlinear mathematical models and their Monte Carlo estimates. *Mathematics and Computers in Simulation*. [doi:10.1016/S0378-4754(00)00270-6](https://doi.org/10.1016/S0378-4754%2800%2900270-6)
16. Storn, R. and Price, K. (1997). Differential evolution: a simple and efficient heuristic for global optimization over continuous spaces. *Journal of Global Optimization*. [doi:10.1023/A:1008202821328](https://doi.org/10.1023/A:1008202821328)
