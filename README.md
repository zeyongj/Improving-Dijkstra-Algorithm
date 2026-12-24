# Improving Dijkstra's Algorithm

This is my programming project of CMPT 307 (Data Structures and Algorithms) at Simon Fraser University. It compares three algorithms for finding the shortest path between two nodes of a road network, and measures how many nodes each of them has to visit:

- **Dijkstra**, the baseline, which explores in every direction.
- **A\***, which uses the straight line distance to the end node to search in the right direction.
- **A\* with Landmarks**, which also uses precomputed shortest path distances to a few landmark nodes.

All three always find the same shortest distance. The better the estimate, the fewer nodes are visited.

## Results

Average of 20 random queries on `graph1000.txt`, with seed 307:

| Algorithm | Visited nodes | Saving compared to Dijkstra |
| --- | ---: | ---: |
| Dijkstra | 482.50 | - |
| A\* | 209.15 | 56.65% |
| A\* with Landmarks | 95.10 | 80.29% |

## Usage

A compiler with C++11 support is required. Run the program in the folder that contains `graph1000.txt`:

```bash
c++ -std=c++11 -O2 project.cpp -o project
./project 307
```

The argument is the seed of the random queries, and 307 reproduces the results above. Without it, the queries are different each time. The seed used is written to `Second_Part_Savings.txt`.

Each run overwrites the four result files.

## Files

| File | Content |
| --- | --- |
| `project.cpp` | The program |
| `graph1000.txt` | The input graph: the latitude and longitude of 1000 nodes, a blank line, and then the neighbors of each node |
| `First_Part_Dijkstra_Algorithm_Result.txt` | Distance and number of visited nodes of each query, using Dijkstra |
| `First_Part_A_Star_Algorithm_Result.txt` | The same, using A\* |
| `First_Part_A_Star_Algorithm_with_Landmarks_Results.txt` | The same, using A\* with Landmarks |
| `Second_Part_Savings.txt` | Average savings of the two improved algorithms |
| `ProjectDetails.pptx` | The project instructions |
| `Introduction of Project of CMPT 307.pdf` | The introduction submitted in 2019, which describes the original version of the program |
| `2026-revisit/` | A research plan and pilot study on landmarks for changing traffic |

## How it works

The three algorithms share the same search with a binary heap. They only differ in `to_t(u)`, the estimate of the distance from a node `u` to the end node `t`. The search always continues with the node that has the smallest `dist(u) + to_t(u)`. The result is correct as long as the estimate never exceeds the real distance and satisfies the triangle inequality along every edge.

| Algorithm | `to_t(u)` |
| --- | --- |
| Dijkstra | 0 |
| A\* | Straight line distance from `u` to `t` |
| A\* with Landmarks | The maximum of the straight line distance and <code>&#124;dist_z(u) - dist_z(t)&#124;</code> for each landmark `z` |

- **Straight line distance.** The distance formula in the instructions scales the longitude differently for each pair of nodes, so it does not strictly satisfy the triangle inequality. The estimate uses the smallest scale of the whole map instead, which does. The lengths of the edges still follow the instructions.
- **Landmarks.** `dist_z` holds the shortest path distances from a landmark `z` to all nodes, computed once before the queries. The program first collects 8 candidates that are far away from each other, and then keeps the 3 that improve the estimates the most on a sample of node pairs.

## References

- [Dijkstra's algorithm on GeeksforGeeks](https://www.geeksforgeeks.org/dijkstras-algorithm-for-adjacency-list-representation-greedy-algo-8/), for the pseudocode of Dijkstra
- [A\* search algorithm on Wikipedia](https://en.wikipedia.org/wiki/A*_search_algorithm#Pseudocode), for the pseudocode of A\*
- [dijkstra.cpp by braeden-mulligan](https://github.com/braeden-mulligan/cmpt307/blob/master/dijkstra.cpp), which inspired this project and from which some of the code was modified. I would like to express my great appreciation to the author.

## License

This work is licensed under [Apache License, Version 2.0](https://www.apache.org/licenses/LICENSE-2.0) (or any later version). 

`SPDX-License-Identifier: Apache-2.0-or-later`

## Disclaimer

This repository is ONLY for backup. Students should NEVER use this repository to finish their works, IN ANY WAY.

It is expected that within this course, the highest standards of academic integrity will be maintained, in
keeping with SFU’s Policy S10.01, `Code of Academic Integrity and Good Conduct`.

In this class, collaboration is encouraged for in-class exercises and the team components of the assignments, as well
as task preparation for group discussions. However, individual work should be completed by the person
who submits it. Any work that is independent work of the submitter should be clearly cited to make its
source clear. All referenced work in reports and presentations must be appropriately cited, to include
websites, as well as figures and graphs in presentations. If there are any questions whatsoever, feel free
to contact the course instructor about any possible grey areas.

Some examples of unacceptable behaviour:
- Handing in assignments/exercises that are not 100% your own work (in design, implementation,
wording, etc.), without a clear/visible citation of the source.
- Using another student's work as a template or reference for completing your own work.
- Using any unpermitted resources during an exam.
- Looking at, or attempting to look at, another student's answer during an exam.
- Submitting work that has been submitted before, for any course at any institution.

All instances of academic dishonesty will be dealt with severely and according to SFU policy. This means
that Student Services will be notified, and they will record the dishonesty in the student's file. Students
are strongly encouraged to review SFU’s Code of Academic Integrity and Good Conduct (S10.01) available
online at: http://www.sfu.ca/policies/gazette/student/s10-01.html.

## Author

Zeyong Jin

December 25th, 2019
