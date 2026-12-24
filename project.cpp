//----------------------------------------------------------------------------PREDEFINITIONS--------------------------------------------------------------------------------
#define _USE_MATH_DEFINES	// Must come before any header, otherwise M_PI may be missing on MSVC
#include <algorithm>
#include <cctype>
#include <cerrno>
#include <cmath>	// For using the value of pi
#include <cstdlib>
#include <fstream>
#include <iomanip>  // For increasing precision of doubles
#include <iostream>
#include <limits>   // For setting infinity values
#include <queue>    // For using queue
#include <random>   // For generating the queries
#include <sstream>
#include <string>
#include <utility>  // For creating pair
#include <vector>
using namespace std;

const int NUM_OF_VERTICES = 1000;
const int NUM_OF_QUERIES = 20;
const int NUM_OF_LANDMARKS = 3;
const int NUM_OF_CANDIDATES = 8;      // Landmarks are picked out of this many well spread nodes
const int NUM_OF_SAMPLE_PAIRS = 1000; // Pairs used to judge how good a candidate landmark is
const double INFINITE_DISTANCE = numeric_limits<double>::infinity();
const string SEPARATOR(104, '-');

//----------------------------------------------------------------------------PREPARATIONS-----------------------------------------------------------------------------------

// First we need to define the graph G(V,E)
// Nodes are numbered from 1 in graph1000.txt and in the results, and from 0 inside the program.
typedef pair <double, double> coordinates; // Define the coordinates of nodes.
typedef pair<int, double> neighbor_and_cost;  // Define the adjacent neighbor node # which is an int and cost which is a double
typedef vector<neighbor_and_cost> set_of_neighbors; // Define set of adjacent neighbors linked to a node

// Then we need to define the type of a vertex
struct Vertex
{
	coordinates x_y; // Set coordinates of the node, lat for x, long for y
	coordinates flat; // The same position in meters on a flat map, see projectNodes
	set_of_neighbors adjacent_and_number; // Set a vector to store adjacent list of neighbors and costs
};

typedef vector<Vertex> graph;

// We need a comparator to make priority queue pop minimum element each time.
struct cost_in_comparision
{
	bool operator()(const neighbor_and_cost &c1, const neighbor_and_cost &c2) const
	{
		return c1.second > c2.second;
	}
};

const double EARTH_RADIUS = 6371009;
const double RADIAN = (2 * M_PI) / 360;

// Now we are able to calculate the distance by applying the method in instruction.
double distance(const coordinates &x_y_1, const coordinates &x_y_2)
{
	double dlat = RADIAN * (x_y_2.first - x_y_1.first);
	double mlat = RADIAN * (x_y_2.first + x_y_1.first) / 2;
	double dlon = cos(mlat) * RADIAN * (x_y_2.second - x_y_1.second);
	return EARTH_RADIUS * sqrt(dlat * dlat + dlon * dlon);
}

// The distance above scales the longitude by a cosine that depends on both nodes, so it does not strictly
// satisfy the triangle inequality, which A* relies on. Scaling by the smallest cosine of the whole map instead
// gives an ordinary flat map, where the inequality always holds and where no edge is longer than its real cost.
void projectNodes(graph &G)
{
	double max_latitude = 0;
	for (const Vertex &node : G)
		max_latitude = max(max_latitude, abs(node.x_y.first));
	double min_cosine = cos(RADIAN * max_latitude);

	for (Vertex &node : G)
		node.flat = make_pair(EARTH_RADIUS * RADIAN * node.x_y.first, EARTH_RADIUS * RADIAN * min_cosine * node.x_y.second);
}

void inputError(const string &file_name, const string &line)
{
	cerr << "Unexpected content in " << file_name << ": \"" << line << "\"" << endl;
	exit(1);
}

// Read the next non-empty line, and split "number : rest" into the node (numbered from 0) and the rest
int readNode(istream &input, const string &file_name, string &rest)
{
	string line = "";
	while (getline(input, line))
	{
		if (line.find_first_not_of(" \t\r") == string::npos)
			continue;

		size_t colon = line.find(':');
		int node = atoi(line.c_str());
		if (colon == string::npos || node < 1 || node > NUM_OF_VERTICES)
			inputError(file_name, line);
		rest = line.substr(colon + 1);
		return node - 1;
	}
	inputError(file_name, "end of file");
	return -1;
}

// Input the data: one line of coordinates per vertex, and then one line of neighbors per vertex
graph inputData(const string &file_name)
{
	ifstream input(file_name.c_str());
	if (!input)
	{
		cerr << "Failed to read " << file_name << endl;
		exit(1);
	}

	graph G(NUM_OF_VERTICES);
	string rest = "";

	for (int i = 0; i < NUM_OF_VERTICES; i++)
	{
		int node = readNode(input, file_name, rest);
		istringstream values(rest);
		char comma = 0;
		if (!(values >> G[node].x_y.first >> comma >> G[node].x_y.second) || comma != ',')
			inputError(file_name, rest);
	}

	for (int i = 0; i < NUM_OF_VERTICES; i++)
	{
		int node = readNode(input, file_name, rest);
		replace(rest.begin(), rest.end(), ',', ' ');
		istringstream values(rest);
		int neighbor = 0;
		while (values >> neighbor)
		{
			if (neighbor < 1 || neighbor > NUM_OF_VERTICES)
				inputError(file_name, rest);
			G[node].adjacent_and_number.push_back(make_pair(neighbor - 1, distance(G[node].x_y, G[neighbor - 1].x_y)));
		}
	}

	projectNodes(G);
	return G;
}

//------------------------------------------------------------------------THREE ALGORITHMS-----------------------------------------------------------------------------------
// The three algorithms only differ in to_t, the estimate of the distance from a node to the end node, so they share one search.
// to_t must never overestimate, and must satisfy to_t(u) <= cost(u, v) + to_t(v) for every edge.
// Then the distance of a node is final the first time it leaves the heap.

struct search_result
{
	double length;	// Shortest distance from start to end, infinite if end is unreachable
	int visited;	// Number of nodes expanded before reaching end
};

const int NO_END = -1;	// Search the whole graph instead of stopping at an end node

// dist receives the distances from start. Only those of visited nodes and of end are guaranteed to be final.
template <typename Estimate>
int search(const graph &G, const int start, const int end, Estimate to_t, vector<double> &dist)
{
	int counter = 0;
	dist.assign(G.size(), INFINITE_DISTANCE); // First set all distances to infinity
	vector<char> discovered(G.size(), false);
	priority_queue<neighbor_and_cost, vector<neighbor_and_cost>, cost_in_comparision> Heap;

	dist[start] = 0;
	Heap.push(make_pair(start, to_t(start)));

	while (!Heap.empty())
	{
		int aShort = Heap.top().first; // Find the most promising node in the queue
		Heap.pop();

		if (aShort == end)
			break;
		if (discovered[aShort])	// An outdated entry, the node has already left the heap with a shorter distance
			continue;
		discovered[aShort] = true;
		counter++;

		for (const neighbor_and_cost &edge : G[aShort].adjacent_and_number)   // for all edges e of E
		{
			int v = edge.first;  // Neighbor's node number
			double length = dist[aShort] + edge.second;
			if (dist[v] > length)
			{
				dist[v] = length;
				Heap.push(make_pair(v, length + to_t(v)));   // Instead of decreasing the key
			}
		}
	}
	return counter;
}

template <typename Estimate>
search_result shortestPath(const graph &G, const int start, const int end, Estimate to_t)
{
	vector<double> dist;
	int visited = search(G, start, end, to_t, dist);
	return search_result{ dist[end], visited };
}

// 1st:
// Pseudocode of Dijkstra Algorithm with heap
// process: Dijkstra Algorithm(graph G, int start, int end)
// Input: a graph G, an int start indicating the number of the starting node , an int end indicating the number of end node
// Output: the shortestimation path of graph G
/* Step 1:Initialize distances of all vertices as infinite.
   Step 2: Create an empty priority_queue heap. Every item of heap is a pair (distance, vertex). Distance is used used as first item  of pair as first item is by default used to compare two pairs.
   Step 3: Insert source vertex into heap and make its distance as 0.
   Step 4: While either pq doesn't become empty
		a) Extract minimum distance vertex from pq. 
			Let the extracted vertex be u.
		b) Loop through all adjacent of u and do 
			following for every vertex v.
				If there is a shorter path to v
					through u. 
				If dist[v] > dist[u] + weight(u, v)
					Update distance of v, i.e., do
					dist[v] = dist[u] + weight(u, v)
               Insert v into the pq (Even if v is already there)

	thanks to the website: https://www.geeksforgeeks.org/dijkstras-algorithm-for-adjacency-list-representation-greedy-algo-8/
 */
double noEstimate(int)
{
	return 0;
}

search_result Dijkstra_Algorithm(const graph &G, const int start, const int end)
{
	return shortestPath(G, start, end, noEstimate);
}

// 2nd:
// Pseudocode of A* Algorithm
// process: A* Algorithm(graph G, int start,int end)
// Input: a graph G, an int start indicating the number of the starting node , an int end indicating the number of end node
// Output: the shortestimation path of graph G
/*  function reconstruct_path(cameFrom, current)
    total_path := {current}
    while current in cameFrom.Keys:
        current := cameFrom[current]
        total_path.prepend(current)
    return total_path
	// A* finds a path from start to goal.
	// h is the heuristic function. h(n) estimates the cost to reach goal from node n.
	function A_Star(start, goal, h)
    // The set of discovered nodes that may need to be (re-)expanded.
    // Initially, only the start node is known.
    openSet = {start}

    // For node n, cameFrom[n] is the node immediately preceding it on the cheapest path from start to n currently known.
    cameFrom = an empty map

    // For node n, gScore[n] is the cost of the cheapest path from start to n currently known.
    gScore = map with default value of Infinity
    gScore[start] = 0

    // For node n, fScore[n] = gScore[n] + h(n).
    fScore = map with default value of Infinity
    fScore[start] = h(start)

    while openSet is not empty
        current = the node in openSet having the lowest fScore[] value
        if current = goal
            return reconstruct_path(cameFrom, current)

        openSet.Remove(current)
        for each neighbor of current
            // d(current,neighbor) is the weight of the edge from current to neighbor
            // tentative_gScore is the distance from start to the neighbor through current
            tentative_gScore = gScore[current] + d(current, neighbor)
            if tentative_gScore < gScore[neighbor]
                // This path to neighbor is better than any previous one. Record it!
                cameFrom[neighbor] = current
                gScore[neighbor] = tentative_gScore
                fScore[neighbor] = gScore[neighbor] + h(neighbor)
                if neighbor not in openSet
                    openSet.add(neighbor)

    // Open set is empty but goal was never reached
    return failure
	thanks to the website: https://en.wikipedia.org/wiki/A*_search_algorithm#Pseudocode
 */
double straightLine(const graph &G, const int u, const int v)
{
	double dx = G[u].flat.first - G[v].flat.first;
	double dy = G[u].flat.second - G[v].flat.second;
	return sqrt(dx * dx + dy * dy);
}

search_result A_Star_Algorithm(const graph &G, const int start, const int end)
{
	return shortestPath(G, start, end, [&](int u) { return straightLine(G, u, end); });
}

// 3rd:
// A* with landmarks Algorithm
// A landmark z is a node whose shortest path distances dist_z to all nodes are computed once, before any query.
// The graph is undirected, so by the triangle inequality to_t(u) = |dist_z(u) - dist_z(t)| never overestimates.
// We take the maximum over all landmarks and the straight line estimate of A*, which is the tightest of them all.
struct landmark
{
	int node;
	vector<double> dist;
};

// The bound given by one landmark on the distance between u and v
double landmarkEstimate(const landmark &z, const int u, const int v)
{
	double estimate = abs(z.dist[u] - z.dist[v]);
	return estimate > 0 ? estimate : 0;	// Not a number when neither u nor v can be reached from z
}

// Choose the landmarks, in two steps:
// 1. Collect candidates which are far away from each other, by always adding the node farthest from the ones we have.
// 2. Repeatedly take the candidate which raises the estimates the most on a fixed sample of pairs.
vector<landmark> chooseLandmarks(const graph &G)
{
	vector<landmark> candidates;
	vector<double> dist_to_candidates;
	search(G, 0, NO_END, noEstimate, dist_to_candidates); // Any node can be used to find the first candidate
	for (int i = 0; i < NUM_OF_CANDIDATES; i++)
	{
		landmark z;
		z.node = max_element(dist_to_candidates.begin(), dist_to_candidates.end()) - dist_to_candidates.begin();
		search(G, z.node, NO_END, noEstimate, z.dist);
		for (size_t u = 0; u < G.size(); u++)
			dist_to_candidates[u] = i == 0 ? z.dist[u] : min(dist_to_candidates[u], z.dist[u]);
		candidates.push_back(z);
	}

	mt19937 generator(307); // A fixed seed, so that the same graph always has the same landmarks
	vector<pair<int, int> > pairs;
	vector<double> estimates;
	for (int i = 0; i < NUM_OF_SAMPLE_PAIRS; i++)
	{
		int u = generator() % G.size();
		int v = generator() % G.size();
		pairs.push_back(make_pair(u, v));
		estimates.push_back(straightLine(G, u, v));
	}

	vector<landmark> landmarks;
	while (landmarks.size() < NUM_OF_LANDMARKS)
	{
		size_t best = 0;
		double best_gain = -1;
		for (size_t c = 0; c < candidates.size(); c++)
		{
			double gain = 0;
			for (size_t i = 0; i < pairs.size(); i++)
				gain += max(0.0, landmarkEstimate(candidates[c], pairs[i].first, pairs[i].second) - estimates[i]);
			if (gain > best_gain)
			{
				best = c;
				best_gain = gain;
			}
		}

		for (size_t i = 0; i < pairs.size(); i++)
			estimates[i] = max(estimates[i], landmarkEstimate(candidates[best], pairs[i].first, pairs[i].second));
		landmarks.push_back(candidates[best]);
		candidates.erase(candidates.begin() + best);
	}
	return landmarks;
}

search_result A_Star_Algorithm_with_Landmarks(const graph &G, const vector<landmark> &landmarks, const int start, const int end)
{
	return shortestPath(G, start, end, [&](int u)
	{
		double estimate = straightLine(G, u, end);
		for (const landmark &z : landmarks)
			estimate = max(estimate, landmarkEstimate(z, u, end));
		return estimate;
	});
}

//------------------------------------------------------------------------------RESULTS--------------------------------------------------------------------------------------
// Everything we record about one algorithm: its own result file, and the totals used for the savings
struct report
{
	string name;
	ofstream out;
	double total_visited;
	double total_length;

	report(const string &algorithm, const string &file_name) : name(algorithm), out(file_name.c_str()), total_visited(0), total_length(0)
	{
		if (!out)
		{
			cerr << "Failed to write to " << file_name << endl;
			exit(1);
		}
		out << fixed << setprecision(6);
	}

	void add(const int start, const int end, const search_result &result)
	{
		out << SEPARATOR << endl;
		out << name << " Algorithm is in Process:" << endl;
		out << "Starting node = No." << start + 1 << endl;
		out << "End node = No." << end + 1 << endl << endl;
		out << name << " Algorithm's Results: " << endl;
		if (isinf(result.length))
			out << "End node is unreachable!" << endl;
		else
		{
			out << "The shortest distance using " << name << " Algorithm is " << result.length << " meters." << endl;
			total_visited += result.visited;
			total_length += result.length;
		}
		out << "The number of vertices that " << name << " Algorithm has visited is " << result.visited << "." << endl;
		out << SEPARATOR << endl << endl;
	}
};

void writeSavings(const string &file_name, const unsigned int seed, const vector<landmark> &landmarks, const int queries,
	const report &dijkstra, const report &a_star, const report &a_star_landmarks)
{
	ofstream out(file_name.c_str());
	if (!out)
	{
		cerr << "Failed to write to " << file_name << endl;
		exit(1);
	}

	const report *all[] = { &dijkstra, &a_star, &a_star_landmarks };
	const report *improved[] = { &a_star, &a_star_landmarks };

	out << fixed << setprecision(2);
	out << SEPARATOR << endl;
	out << "Seed of the random queries: " << seed << endl;
	out << "Queries with a path: " << queries << " out of " << NUM_OF_QUERIES << endl;
	out << "Landmarks:";
	for (const landmark &z : landmarks)
		out << " No." << z.node + 1;
	out << endl;
	if (queries == 0)
		return;

	out << SEPARATOR << endl;
	out << "Saving on nodes" << endl;
	out << "Given:" << endl;
	for (const report *r : all)
		out << r->name << " visited an average of " << r->total_visited / queries << " nodes." << endl;
	out << endl << "We can determine that: " << endl;
	for (const report *r : improved)
	{
		double saving = dijkstra.total_visited - r->total_visited;	// Negative if the algorithm is worse than Dijkstra
		out << "When using " << r->name << " Algorithm instead of Dijkstra Algorithm, saving on nodes is " << saving / queries << " nodes";
		if (dijkstra.total_visited > 0)
			out << " (" << 100 * saving / dijkstra.total_visited << "%)";
		out << "." << endl;
	}
	out << endl << SEPARATOR << endl;
	out << "Shortest distances" << endl;
	for (const report *r : all)
		out << r->name << " found an average distance of " << r->total_length / queries << " meters." << endl;
	out << endl << SEPARATOR << endl;
	out << "All the algorithms found the same shortest distance for every query. They only differ in the number of visited nodes." << endl;
	out << SEPARATOR << endl;
	out << "THIS IS THE END OF THE PROJECT OF CMPT 307-D100: DATA STRUCTURES AND ALGORITHMS." << endl;
}

bool sameLength(const double a, const double b)
{
	return a == b || abs(a - b) < 1e-6;	// The first test is for two infinite lengths
}

//--------------------------------------------------------------------------MAIN FUNCTION---------------------------------------------------------------------------------
// Usage: project [seed]
// The queries are different each time, unless the seed of a previous run is given.
int main(int argc, char *argv[])
{
	unsigned int seed = random_device()();
	if (argc > 1)
	{
		char *rest = NULL;
		errno = 0;
		unsigned long value = strtoul(argv[1], &rest, 10);
		if (argc > 2 || !isdigit((unsigned char)argv[1][0]) || *rest != '\0' || errno != 0 || value > numeric_limits<unsigned int>::max())
		{
			cerr << "Usage: " << argv[0] << " [seed]" << endl;
			return 1;
		}
		seed = value;
	}
	mt19937 generator(seed);

	graph G = inputData("graph1000.txt");
	vector<landmark> landmarks = chooseLandmarks(G);

	report dijkstra("Dijkstra", "First_Part_Dijkstra_Algorithm_Result.txt");
	report a_star("A*", "First_Part_A_Star_Algorithm_Result.txt");
	report a_star_landmarks("A* with Landmarks", "First_Part_A_Star_Algorithm_with_Landmarks_Results.txt");

	// Generate 20 random queries for applying Dijkstra, A*, and A* with Landmarks
	int queries = 0;
	for (int i = 0; i < NUM_OF_QUERIES; i++)
	{
		int start = generator() % G.size();
		int end = generator() % G.size();
		search_result result_1 = Dijkstra_Algorithm(G, start, end);
		search_result result_2 = A_Star_Algorithm(G, start, end);
		search_result result_3 = A_Star_Algorithm_with_Landmarks(G, landmarks, start, end);
		if (!sameLength(result_1.length, result_2.length) || !sameLength(result_1.length, result_3.length))
		{
			cerr << "The algorithms disagree on the distance from No." << start + 1 << " to No." << end + 1 << endl;
			return 1;
		}

		dijkstra.add(start, end, result_1);
		a_star.add(start, end, result_2);
		a_star_landmarks.add(start, end, result_3);
		if (!isinf(result_1.length))
			queries++;
	}

	writeSavings("Second_Part_Savings.txt", seed, landmarks, queries, dijkstra, a_star, a_star_landmarks);
	cout << "Finished " << NUM_OF_QUERIES << " queries with seed " << seed << ". See Second_Part_Savings.txt for the summary." << endl;
	return 0;
}
