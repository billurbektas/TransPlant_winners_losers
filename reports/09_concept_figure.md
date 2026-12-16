# Step 09: The concept figure (Fig 1)

Draws the concept figure, main Fig 1 (decided 16 Dec). Left: the 42 experiments in climate space at the positions of step 10's map, discs and names coloured by warming, each name with its origin and destination elevation. Right: DE Grainau opened up into a resident winner and loser (sign of the resident's strength from year 3, step 03b) and a novel winner and loser (a colonizer that arrives in the warmed turfs, and one in the colonizer pool that never does, step 07a), the three questions on consistency and properties, and question 4, the prediction of a new gradient, joined to an illustrative point inside the cloud of experiments. Labels are placed by a search over places next to and around each disc that avoids overlaps, crossing lines and lines through discs; the connector boxes are placed as low as their lines allow without crossing anything.

## Counts

| item | n |
| --- | --- |
| resident effects (03b) | 1004 |
| experiments | 42 |
| colonizer effects (07a) | 379 |
| experiments sharing a destination climate | 15 |
| distinct destination climates | 33 |
| labels next to their disc | 40 |
| labels farther out, with a longer line | 2 |
| label pairs overlapping or crossing | 0 |
| labels or lines on a disc | 0 |
| connector lines crossing something | 0 |

## The four example species at DE Grainau

| row | role | species | strength at DE Grainau (% points) | silhouette |
| --- | --- | --- | --- | --- |
| Resident | Winner | Achillea millefolium | +1.58 (SE 0.77) | Seraina Lisa Cappelli, CC0 1.0 |
| Resident | Loser | Lotus corniculatus | -0.62 (SE 0.59) | Alexander Neubauer, CC0 1.0 |
| Novel | Winner | Plantago lanceolata | +0.95 (SE 0.18) | Guillaume Dera, CC0 1.0 |
| Novel | Loser | Cynosurus cristatus | -0.00 (SE 0.03) | Guillaume Dera, CC0 1.0 |

## Figure

![Fig 1, concept figure](../figures/main/fig1.png)

## Warnings captured

None.

## Deviations from PLAN.md

- Main Fig 1 is new (decided 16 Dec): PLAN.md's figure map has no concept figure. The Sankey, the residents' and the colonizers' classification become Figs 2 to 4; the map of modelled effects (old Fig 4) becomes appendix Fig S10a beside the count pies (Fig S10b), so the appendix keeps its order.
- The silhouettes are PhyloPic images (all CC0), fetched once by `prep/phylopic_silhouettes.R` outside the project library (rphylopic is not in renv) and stored as pixel runs in `data/derived/prep/`; this step draws them with ggplot2 alone.
- The point to be predicted (17.45 °C, 280 mm) is illustrative, not an experiment of the network.
- The script is longer than 300 lines: the label search and the connector placement need their geometry in one place.
