# 2026 Revisit: Landmarks for Changing Traffic

This folder is a plan for turning the 2019 course project into PhD level research. It contains the research question, a pilot study that tests it on `graph1000.txt`, and the next steps.

**Research question.** A\* with Landmarks relies on distances that were computed in advance. When traffic changes the edge weights, those distances become outdated. How much of them has to be updated to keep the search fast, and what can be guaranteed when they are only partly up to date?

**Why this question.** In the pilot, traffic more than doubles the number of nodes that A\* with Landmarks visits. Choosing better landmarks doesn't help. Updating their distances does, and updating a small part of them already recovers most of the loss.

## Directions considered

| Direction | State of the art | Decision |
| --- | --- | --- |
| A faster worst case than Dijkstra | Beaten for directed graphs in 2025 [1], with further improvements in 2026 [2, 3] | Rejected: very competitive, and far from this project |
| Better choice of landmarks, fixed weights | Greedy selection has a proven guarantee, both for the number of excluded nodes [4] and for the average estimate [5, 6] | Rejected: in the pilot, greedy is within 2% of the exact optimum for two landmarks |
| Choice of landmarks for changing weights | Named as future work in [4], and I found no later answer | Rejected: no measurable effect in the pilot |
| **Partly updated landmarks for changing weights** | Known: update everything, or nothing [7]. I found nothing in between with a guarantee | **Chosen** |

This table is based on a short literature search in December 2026. A full review is the first step of the plan.

## Pilot study

The pilot uses synthetic traffic on the 1000 nodes of this project. Every scenario is off-peak, a morning or evening rush hour in a fixed area, or an incident in a random area. The forecast is the average of 40 past scenarios, by type. All numbers are averages over 16 replicates with new scenarios, using 3 landmarks and the straight line estimate.

| Distances used by the landmarks | Visited nodes | Nodes updated per landmark |
| --- | ---: | ---: |
| Free flow, never updated | 199.9 ± 7.3 | 0% |
| Forecast lowered to 90%, then repaired | 154.0 ± 5.8 | 11.8% |
| Forecast lowered to 95%, then repaired | 135.3 ± 5.7 | 22.1% |
| Forecast, then repaired | 117.4 ± 5.3 | 77.4% |
| Recomputed for every scenario | 93.5 ± 1.2 | all |
| *For comparison: Dijkstra, with traffic* | 498.8 ± 2.3 | |
| *For comparison: exact free flow distance to the end node, with traffic* | 148.3 ± 7.7 | |
| *For comparison: landmarks without any traffic* | 82.4 ± 1.0 | |

1. **The choice of landmarks is not the problem.** Choosing them for traffic instead of free flow changes the result by 0.5 ± 1.1 nodes.
2. **Precomputing more is not enough.** Even the exact free flow distance between all pairs of nodes is worse than three landmarks with current distances. Proposition 3 explains why.
3. **Partial updates work.** With 22% of the updates, the forecast closes 61% of the gap between never updating and always recomputing.
4. **Unforeseen incidents remain hard.** There, the repaired forecast visits 199.0 ± 27.2 nodes, compared with 213.5 ± 25.7 for free flow.

The full output is in [pilot_results.txt](pilot_results.txt).

**Limits of the pilot.** The graph is small and undirected, the traffic is invented, and its rush hours always hit the same areas, which favors the forecast. The forecast also needs one set of stored distances per type of traffic. The results show that the question is worth asking, not that the method works on real roads.

## What can be proven already

Let `w` be the current weights and `d` the shortest path distances under `w`. A *label* is any number `φ(u)` stored for each node, and it gives the estimate `|φ(u) - φ(t)|` for the distance from `u` to `t`. The labels of a landmark `z` are normally its distances `d(z, u)`.

**Proposition 1 (valid labels).** If `|φ(u) - φ(v)| ≤ w(u, v)` for every edge, the estimate is consistent and never too high, for every end node.

*Proof.* Adding the inequality along a shortest path gives `|φ(u) - φ(t)| ≤ d(u, t)`. For an edge `(u, v)`, `|φ(u) - φ(t)| ≤ |φ(u) - φ(v)| + |φ(v) - φ(t)| ≤ w(u, v) + |φ(v) - φ(t)|`. ∎

So labels don't have to be distances. A forecast can be used as soon as it is made valid.

**Proposition 2 (repair).** For any labels `φ`, let `φ'(v)` be the minimum of `φ(u) + d(u, v)` over all nodes `u`. Then `φ'` is valid, and no valid labels below `φ` are higher. If every `φ(v)` is within `η` of `d(z, v)`, so is every `φ'(v)`. With such labels, A\* only visits nodes `v` with `d(s, v) + h(v) ≤ d(s, t) + 2η`, where `h` is the estimate of the same landmarks with exact distances.

*Proof.* `φ'(v) ≤ φ'(u) + w(u, v)` holds by definition, so `φ'` is valid. If `ψ ≤ φ` is valid, then `ψ(v) ≤ ψ(u) + d(u, v) ≤ φ(u) + d(u, v)` for every `u`, so `ψ ≤ φ'`. For the error, `φ'(v) ≤ φ(v) ≤ d(z, v) + η`, and `φ'(v) ≥ min (d(z, u) - η + d(u, v)) ≥ d(z, v) - η`. Each estimate is therefore at most `2η` below the one with exact distances, and A\* only visits nodes whose distance plus estimate is at most `d(s, t)`. ∎

The repair is a Dijkstra search that starts from the violated edges, so it only touches the nodes that change. If the forecast is right, nothing changes. If it is useless, the repair costs about as much as recomputing.

**Proposition 3 (limit of never updating).** Let `d0` be the distances in free flow, and let traffic only increase the weights. If an estimate doesn't depend on the current traffic and is never too high, A\* must visit every node `v` with `d(s, v) + d0(v, t) < d(s, t)`.

*Proof.* Free flow is a possible situation, so the estimate is at most `d0(v, t)`. The sum `d(s, u) + d0(u, t)` never decreases along a shortest path from `s` to `v`, so all nodes on it stay below `d(s, t)` and are visited before `t`. ∎

**What is new here?** The repair itself is known: it is the consistency procedure of Generalized Adaptive A\* [8], which uses it for a single goal. The combination with learned values follows the idea of repairing infeasible predictions from [9]. I didn't find earlier work that applies it to landmarks, where one repair serves every end node, or that relates the forecast error to the visited nodes. The proofs above are short, so the contribution has to come from the questions below.

## Research questions

**1. Algorithms: where should a limited number of updates be spent?**
The pilot lowers the whole forecast by the same percentage. Lowering it only where traffic is hard to predict should give better estimates for the same number of updates.
- *First step:* choose the reduction of each edge from its past variation, and compare with the table above.
- *Success:* at most 15% more visited nodes than with recomputed distances, with at most 10% of the updates, on real traffic.
- *Stop if:* violations on real traffic are so widespread that most nodes have to be updated anyway.

**2. Theory: how do errors in the labels translate into visited nodes?**
Proposition 2 bounds the detour of the visited nodes by `2η`, but not their number. On a grid with equal weights, even `η = 0` can leave many nodes because there are many shortest paths. The answer must depend on the structure of the network. Such bounds exist for contraction hierarchies, hub labels and transit nodes [10], but I found none for landmarks.
- *First step:* bound the number of nodes with a detour of at most `2η` in graphs of bounded growth.
- *Success:* matching upper and lower bounds for a class of graphs that includes realistic road networks.
- *Fallback:* a lower bound showing that small errors are expensive is also a result.

**3. Learning: can the labels themselves be learned?**
The pilot averages past scenarios. The labels could instead be trained to minimize visited nodes plus the cost of the repair. The repair keeps every route optimal, however bad the prediction is.
- *First step:* bound the number of past days needed, starting from the results for learned heuristics [11] and landmark selection [6].
- *Success:* a guarantee that improves with the quality of the forecast, and a gain over averages on days that were not used for training.

## The strongest objection

Customizable Contraction Hierarchies [12] already handle changing weights very well. On a road network of Europe, they adapt to new weights in 0.58 seconds and then answer a query in 0.3 milliseconds, compared with 2.4 seconds for Dijkstra. CH-Potentials [13] also give A\* exact distances for a fixed lower bound on the weights. A thesis that only claims faster car navigation would fail.

The case for landmarks has to be made where those methods are weak: networks without small separators, weights that differ for each user or robot, and searches with additional constraints. The first large experiment should therefore include both as baselines, and test at least one network that is not a road network.

## Plan

| Period | Work | Result |
| --- | --- | --- |
| Months 1-3 | Full literature review. Repeat the pilot on directed road networks with 0.3 to 1 million nodes and measured traffic | Decision to continue, based on the criteria of question 1 |
| Months 4-12 | Question 1, with the baselines above and open source code | Paper on algorithm engineering (SEA, ALENEX or ESA) |
| Year 2 | Question 2 | Theory paper (ESA or ICALP) |
| Year 3 | Question 3 | Paper on learning and search (AAAI, ICAPS or NeurIPS) |
| Year 4 | Combined system, thesis | Thesis |

Compared with the course project, every experiment also needs networks of realistic size, measured data, strong baselines, running times next to visited nodes, and confidence intervals.

## Running the pilot

From the root of the repository:

```bash
c++ -std=c++17 -O2 -pthread 2026-revisit/pilot.cpp -o pilot
./pilot > 2026-revisit/pilot_results.txt
```

It takes about 20 seconds on a laptop with 10 cores, and always gives the same results.

## References

1. R. Duan, J. Mao, X. Mao, X. Shu, L. Yin. [Breaking the Sorting Barrier for Directed Single-Source Shortest Paths](https://arxiv.org/abs/2504.17033). STOC 2025.
2. R. Duan, X. Mao, X. Shu, L. Yin. [A Faster Directed Single-Source Shortest Path Algorithm](https://arxiv.org/abs/2602.07868). 2026.
3. A. Kadria, L. Roditty. [A Faster Undirected Single-Source Shortest Path Algorithm](https://arxiv.org/abs/2609.15247). 2026.
4. F. Fuchs. [On Preprocessing the ALT-Algorithm](https://i11www.iti.kit.edu/_media/teaching/theses/studienarbeitfabianfuchs.pdf). Student thesis, Karlsruhe, 2010.
5. C. Rayner, N. Sturtevant, M. Bowling. [Subset Selection of Search Heuristics](https://www.ijcai.org/Abstract/13/101). IJCAI 2013.
6. A. T. Le, V. Ngo. [AAC: Admissible-by-Architecture Differentiable Landmark Compression for ALT](https://arxiv.org/abs/2604.20744). TMLR 2026.
7. D. Delling, D. Wagner. [Landmark-Based Routing in Dynamic Graphs](https://doi.org/10.1007/978-3-540-72845-0_5). WEA 2007. Read through the summary in K. Hanauer, M. Henzinger, C. Schulz, [Recent Advances in Fully Dynamic Graph Algorithms](https://arxiv.org/abs/2102.11169).
8. X. Sun, S. Koenig, W. Yeoh. [Generalized Adaptive A\*](https://idm-lab.org/bib/abstracts/Koen08b.html). AAMAS 2008.
9. M. Dinitz, S. Im, T. Lavastida, B. Moseley, S. Vassilvitskii. [Faster Matchings via Learned Duals](https://arxiv.org/abs/2107.09770). NeurIPS 2021.
10. J. Blum, S. Funke, S. Storandt. [Sublinear Search Spaces for Shortest Path Planning in Grid and Road Networks](https://doi.org/10.1609/aaai.v32i1.12075). AAAI 2018.
11. S. Sakaue, T. Oki. [Sample Complexity of Learning Heuristic Functions for Greedy-Best-First and A\* Search](https://arxiv.org/abs/2205.09963). NeurIPS 2022.
12. T. Bläsius, V. Buchhold, D. Wagner, T. Zeitz, M. Zündorf. [Customizable Contraction Hierarchies: A Survey](https://arxiv.org/abs/2502.10519). 2025.
13. B. Strasser, T. Zeitz. [A Fast and Tight Heuristic for A\* in Road Networks](https://arxiv.org/abs/1910.12526). SEA 2021.

The landmark method itself is from A. Goldberg and C. Harrelson, [Computing the Shortest Path: A\* Search Meets Graph Theory](https://www.cs.princeton.edu/courses/archive/spring06/cos423/Handouts/GH05.pdf), SODA 2005.
