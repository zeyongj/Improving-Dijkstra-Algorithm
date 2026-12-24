// Pilot experiments for the research plan in README.md.
//
// Question: if the edge weights change with the traffic, what keeps the landmarks useful?
//
// An "item" is a landmark z together with the reference metric r on which its distances were computed. Given the
// current weights w, let c be the smallest ratio w(e) / r(e) over all edges. Then c * |dist_r(z, u) - dist_r(z, t)|
// is a valid and consistent estimate for w, whatever the traffic is.
//
// Traffic is synthetic. Run it from the root of the repository, as described in README.md.
#define main project_main
#include "../project.cpp"
#undef main
#include <array>
#include <atomic>
#include <cstdint>
#include <map>
#include <thread>

const double EPSILON = 1e-6; // Meters, to absorb rounding errors
const int REPLICATES = 16;
const int WORDS = (NUM_OF_VERTICES + 63) / 64;
typedef array<uint64_t, WORDS> node_set;

struct metric
{
	graph G;
	vector<vector<double> > dist; // dist[z][u], for every possible landmark z
};

struct item
{
	int reference;	// Index of the reference metric
	int z;
};

struct query
{
	int scenario;
	int start, end;
	vector<double> dist; // From start, under the weights of the scenario
};

// A set of queries, each asked under one of the scenarios
struct workload
{
	vector<graph> scenarios;
	vector<string> types;
	vector<query> queries;
};

double uniform(mt19937 &generator, const double low, const double high)
{
	return low + (high - low) * (generator() / 4294967296.0);
}

//------------------------------------------------------------------------------TRAFFIC--------------------------------------------------------------------------------------
// Multiply the length of every edge by 1 + noise, and by factor if its middle is inside a disc
graph congest(const graph &G, mt19937 &generator, const double noise, const double factor, const double center_x, const double center_y)
{
	double min_x = INFINITE_DISTANCE, max_x = -INFINITE_DISTANCE, min_y = INFINITE_DISTANCE, max_y = -INFINITE_DISTANCE;
	for (const Vertex &node : G)
	{
		min_x = min(min_x, node.flat.first);
		max_x = max(max_x, node.flat.first);
		min_y = min(min_y, node.flat.second);
		max_y = max(max_y, node.flat.second);
	}
	double radius = 0.25 * max(max_x - min_x, max_y - min_y);
	coordinates center(min_x + center_x * (max_x - min_x), min_y + center_y * (max_y - min_y));

	graph result = G;
	map<pair<int, int>, double> multiplier; // Both directions of a road get the same traffic
	for (size_t u = 0; u < G.size(); u++)
	{
		for (neighbor_and_cost &edge : result[u].adjacent_and_number)
		{
			int v = edge.first;
			pair<int, int> road((int)u < v ? (int)u : v, (int)u < v ? v : (int)u);
			if (multiplier.count(road) == 0)
			{
				double dx = (G[u].flat.first + G[v].flat.first) / 2 - center.first;
				double dy = (G[u].flat.second + G[v].flat.second) / 2 - center.second;
				multiplier[road] = uniform(generator, 1, 1 + noise) * (sqrt(dx * dx + dy * dy) < radius ? factor : 1);
			}
			edge.second *= multiplier[road];
		}
	}
	return result;
}

// Morning and evening congestion always happen in the same areas, incidents happen anywhere
void addScenario(workload &load, const graph &G, mt19937 &generator)
{
	double type = uniform(generator, 0, 1);
	double factor = uniform(generator, 1.5, 3);
	if (type < 0.4)
	{
		load.types.push_back("off-peak");
		load.scenarios.push_back(congest(G, generator, 0.1, 1, 0.5, 0.5));
	}
	else if (type < 0.65)
	{
		load.types.push_back("morning");
		load.scenarios.push_back(congest(G, generator, 0.2, factor, 0.5, 0.35));
	}
	else if (type < 0.9)
	{
		load.types.push_back("evening");
		load.scenarios.push_back(congest(G, generator, 0.2, factor, 0.5, 0.7));
	}
	else
	{
		load.types.push_back("incident");
		double x = uniform(generator, 0, 1);
		double y = uniform(generator, 0, 1);
		load.scenarios.push_back(congest(G, generator, 0.2, 3, x, y));
	}
}

void addQueries(workload &load, mt19937 &generator, const int count)
{
	for (int i = 0; i < count; i++)
	{
		query q;
		q.scenario = i % load.scenarios.size();
		q.start = generator() % NUM_OF_VERTICES;
		do
			q.end = generator() % NUM_OF_VERTICES;
		while (q.end == q.start);
		search(load.scenarios[q.scenario], q.start, NO_END, noEstimate, q.dist);
		load.queries.push_back(q);
	}
}

workload makeTraffic(const graph &G, mt19937 &generator, const int scenarios, const int queries)
{
	workload load;
	for (int i = 0; i < scenarios; i++)
		addScenario(load, G, generator);
	addQueries(load, generator, queries);
	return load;
}

workload makeStatic(const graph &G, mt19937 &generator, const int queries)
{
	workload load;
	load.scenarios.push_back(G);
	load.types.push_back("free flow");
	addQueries(load, generator, queries);
	return load;
}

//-----------------------------------------------------------------------------ESTIMATES-------------------------------------------------------------------------------------
metric makeMetric(const graph &G)
{
	metric m;
	m.G = G;
	m.dist.resize(G.size());
	for (size_t z = 0; z < G.size(); z++)
		search(G, z, NO_END, noEstimate, m.dist[z]);
	return m;
}

// The smallest weight of every edge over all scenarios of one type
bool lowerEnvelope(const workload &load, const string &type, graph &result)
{
	bool found = false;
	for (size_t i = 0; i < load.scenarios.size(); i++)
	{
		if (load.types[i] != type)
			continue;
		if (!found)
			result = load.scenarios[i];
		found = true;
		for (size_t u = 0; u < result.size(); u++)
			for (size_t e = 0; e < result[u].adjacent_and_number.size(); e++)
				result[u].adjacent_and_number[e].second = min(result[u].adjacent_and_number[e].second, load.scenarios[i][u].adjacent_and_number[e].second);
	}
	return found;
}

// scale[r][s]: by how much the estimates of reference metric r must be multiplied to be valid in scenario s
vector<vector<double> > makeScales(const vector<metric> &references, const workload &load)
{
	vector<vector<double> > scale(references.size(), vector<double>(load.scenarios.size(), INFINITE_DISTANCE));
	for (size_t r = 0; r < references.size(); r++)
		for (size_t s = 0; s < load.scenarios.size(); s++)
			for (size_t u = 0; u < references[r].G.size(); u++)
				for (size_t e = 0; e < references[r].G[u].adjacent_and_number.size(); e++)
					scale[r][s] = min(scale[r][s], load.scenarios[s][u].adjacent_and_number[e].second / references[r].G[u].adjacent_and_number[e].second);
	return scale;
}

double itemEstimate(const vector<metric> &references, const vector<vector<double> > &scale, const int scenario, const item &i, const int u, const int t)
{
	const vector<double> &dist = references[i.reference].dist[i.z];
	return scale[i.reference][scenario] * abs(dist[u] - dist[t]);
}

//-----------------------------------------------------------------------------SELECTION-------------------------------------------------------------------------------------
int count(const node_set &nodes)
{
	int total = 0;
	for (uint64_t word : nodes)
		total += __builtin_popcountll(word);
	return total;
}

// covered[q][i]: nodes that Dijkstra visits for query q, and that item i alone excludes
struct coverage
{
	vector<item> items;
	vector<node_set> base;	// What is left to exclude, after the straight line estimate
	vector<vector<node_set> > covered;
};

coverage makeCoverage(const graph &G, const vector<metric> &references, const vector<item> &items, const workload &load)
{
	vector<vector<double> > scale = makeScales(references, load);
	coverage c;
	c.items = items;
	for (const query &q : load.queries)
	{
		double length = q.dist[q.end];
		node_set left = {};
		vector<int> nodes;
		for (int v = 0; v < NUM_OF_VERTICES; v++)
		{
			if (v == q.end || q.dist[v] + straightLine(G, v, q.end) > length + EPSILON)
				continue;
			left[v / 64] |= 1ULL << (v % 64);
			nodes.push_back(v);
		}

		vector<node_set> row(items.size(), node_set());
		for (size_t i = 0; i < items.size(); i++)
			for (int v : nodes)
				if (q.dist[v] + itemEstimate(references, scale, q.scenario, items[i], v, q.end) > length + EPSILON)
					row[i][v / 64] |= 1ULL << (v % 64);
		c.base.push_back(left);
		c.covered.push_back(row);
	}
	return c;
}

// Repeatedly take the item that excludes the most nodes which are still visited
vector<item> greedyCoverage(const coverage &c, const size_t k)
{
	vector<node_set> left = c.base;
	vector<item> chosen;
	while (chosen.size() < k)
	{
		vector<long> gain(c.items.size(), 0);
		for (size_t q = 0; q < left.size(); q++)
			for (size_t i = 0; i < c.items.size(); i++)
				for (int w = 0; w < WORDS; w++)
					gain[i] += __builtin_popcountll(left[q][w] & c.covered[q][i][w]);
		size_t best = max_element(gain.begin(), gain.end()) - gain.begin();
		for (size_t q = 0; q < left.size(); q++)
			for (int w = 0; w < WORDS; w++)
				left[q][w] &= ~c.covered[q][best][w];
		chosen.push_back(c.items[best]);
	}
	return chosen;
}

// Repeatedly take the item that raises the average estimate from start to end the most
vector<item> greedyTightness(const graph &G, const vector<metric> &references, const vector<item> &items, const workload &load, const size_t k)
{
	vector<vector<double> > scale = makeScales(references, load);
	vector<double> estimate;
	for (const query &q : load.queries)
		estimate.push_back(straightLine(G, q.start, q.end));
	vector<item> chosen;
	while (chosen.size() < k)
	{
		double best_total = -1;
		item best = items[0];
		for (const item &i : items)
		{
			double total = 0;
			for (size_t q = 0; q < load.queries.size(); q++)
				total += max(estimate[q], itemEstimate(references, scale, load.queries[q].scenario, i, load.queries[q].start, load.queries[q].end));
			if (total > best_total)
			{
				best_total = total;
				best = i;
			}
		}
		for (size_t q = 0; q < load.queries.size(); q++)
			estimate[q] = max(estimate[q], itemEstimate(references, scale, load.queries[q].scenario, best, load.queries[q].start, load.queries[q].end));
		chosen.push_back(best);
	}
	return chosen;
}

vector<item> farthest(const metric &m, const int first, const size_t k)
{
	vector<double> nearest = m.dist[first];
	vector<item> chosen;
	while (chosen.size() < k)
	{
		int z = max_element(nearest.begin(), nearest.end()) - nearest.begin();
		for (size_t u = 0; u < nearest.size(); u++)
			nearest[u] = chosen.empty() ? m.dist[z][u] : min(nearest[u], m.dist[z][u]);
		chosen.push_back(item{ 0, z });
	}
	return chosen;
}

vector<item> allItems(const size_t references)
{
	vector<item> items;
	for (size_t r = 0; r < references; r++)
		for (int z = 0; z < NUM_OF_VERTICES; z++)
			items.push_back(item{ (int)r, z });
	return items;
}

//-----------------------------------------------------------------------------EVALUATION------------------------------------------------------------------------------------
// Average number of visited nodes, in the worst case of ties, for each type of traffic and "all"
map<string, double> evaluate(const graph &G, const vector<metric> &references, const vector<item> &chosen, const workload &load)
{
	vector<vector<double> > scale = makeScales(references, load);
	map<string, double> visited, queries;
	for (const query &q : load.queries)
	{
		int counter = 0;
		for (int v = 0; v < NUM_OF_VERTICES; v++)
		{
			double left = q.dist[q.end] - q.dist[v] + EPSILON;
			bool excluded = v == q.end || straightLine(G, v, q.end) > left;
			for (size_t i = 0; i < chosen.size() && !excluded; i++)
				excluded = itemEstimate(references, scale, q.scenario, chosen[i], v, q.end) > left;
			counter += !excluded;
		}
		for (const string &type : { string("all"), load.types[q.scenario] })
		{
			visited[type] += counter;
			queries[type]++;
		}
	}
	for (auto &entry : visited)
		entry.second /= queries[entry.first];
	return visited;
}

// The same landmarks, but with distances recomputed for the current traffic
double evaluateRecomputed(const graph &G, const vector<item> &chosen, const workload &load)
{
	vector<vector<vector<double> > > dist(load.scenarios.size(), vector<vector<double> >(chosen.size()));
	for (size_t s = 0; s < load.scenarios.size(); s++)
		for (size_t i = 0; i < chosen.size(); i++)
			search(load.scenarios[s], chosen[i].z, NO_END, noEstimate, dist[s][i]);

	double visited = 0;
	for (const query &q : load.queries)
		for (int v = 0; v < NUM_OF_VERTICES; v++)
		{
			double left = q.dist[q.end] - q.dist[v] + EPSILON;
			bool excluded = v == q.end || straightLine(G, v, q.end) > left;
			for (size_t i = 0; i < chosen.size() && !excluded; i++)
				excluded = abs(dist[q.scenario][i][v] - dist[q.scenario][i][q.end]) > left;
			visited += !excluded;
		}
	return visited / load.queries.size();
}

// The exact free flow distance as the estimate. An estimate that does not depend on the current traffic must also be
// valid in free flow, so none can be better, however much is precomputed or stored (Proposition 3 of README.md).
double evaluatePerfectFreeFlow(const metric &free_flow, const workload &load)
{
	double visited = 0;
	for (const query &q : load.queries)
		for (int v = 0; v < NUM_OF_VERTICES; v++)
			visited += v != q.end && q.dist[v] + free_flow.dist[q.end][v] <= q.dist[q.end] + EPSILON;
	return visited / load.queries.size();
}

double dijkstraNodes(const workload &load)
{
	double visited = 0;
	for (const query &q : load.queries)
		for (int v = 0; v < NUM_OF_VERTICES; v++)
			visited += v != q.end && q.dist[v] <= q.dist[q.end] + EPSILON;
	return visited / load.queries.size();
}

//----------------------------------------------------------------------------EXPERIMENTS------------------------------------------------------------------------------------
// Results of one replicate, by name. Rows are printed in the alphabetical order of the names.
typedef map<string, double> row;

// 1. Do real A* searches visit the nodes that the model predicts, and return the right distance?
row checkModel(const graph &G, const metric &free_flow, mt19937 &generator)
{
	workload load = makeTraffic(G, generator, 20, 1000);
	vector<metric> references(1, free_flow);
	for (const string &type : { "morning", "evening" })
	{
		graph envelope;
		if (lowerEnvelope(load, type, envelope))
			references.push_back(makeMetric(envelope));
	}
	vector<vector<double> > scale = makeScales(references, load);
	row result;
	for (const query &q : load.queries)
	{
		vector<item> chosen;
		for (int i = 0; i < 3; i++)
			chosen.push_back(item{ (int)(generator() % references.size()), (int)(generator() % NUM_OF_VERTICES) });
		auto to_t = [&](int u)
		{
			double estimate = straightLine(G, u, q.end);
			for (const item &i : chosen)
				estimate = max(estimate, itemEstimate(references, scale, q.scenario, i, u, q.end));
			return estimate;
		};
		search_result found = shortestPath(load.scenarios[q.scenario], q.start, q.end, to_t);
		int at_least = 0, at_most = 0;
		for (int v = 0; v < NUM_OF_VERTICES; v++)
		{
			at_least += v != q.end && q.dist[v] + to_t(v) < q.dist[q.end] - EPSILON;
			at_most += v != q.end && q.dist[v] + to_t(v) <= q.dist[q.end] + EPSILON;
		}
		result["searches"]++;
		result["wrong distance"] += !sameLength(found.length, q.dist[q.end]);
		result["outside the predicted range"] += found.visited < at_least || found.visited > at_most;
	}
	return result;
}

// 2. Without traffic: which objective should be optimized, and how close is greedy to the optimum?
row compareObjectives(const graph &G, const metric &free_flow, mt19937 &generator, const bool exact)
{
	vector<metric> references(1, free_flow);
	workload train = makeStatic(G, generator, 500);
	workload test = makeStatic(G, generator, 3000);
	vector<item> items = allItems(1);
	coverage c = makeCoverage(G, references, items, train);
	row result;
	result["0 Dijkstra"] = dijkstraNodes(test);
	result["0 A* with the straight line only"] = evaluate(G, references, vector<item>(), test)["all"];
	for (int k : { 1, 2, 3, 6 })
	{
		string prefix = "k = " + to_string(k) + ", ";
		vector<item> random;
		for (int i = 0; i < k; i++)
			random.push_back(items[generator() % items.size()]);
		result[prefix + "a random"] = evaluate(G, references, random, test)["all"];
		result[prefix + "b farthest point"] = evaluate(G, references, farthest(free_flow, generator() % NUM_OF_VERTICES, k), test)["all"];
		result[prefix + "c greedy, tightness"] = evaluate(G, references, greedyTightness(G, references, items, train, k), test)["all"];
		result[prefix + "d greedy, visited nodes"] = evaluate(G, references, greedyCoverage(c, k), test)["all"];
	}

	if (exact)	// All pairs of landmarks, on the training queries
	{
		long total = 0, best = 0;
		for (const node_set &nodes : c.base)
			total += count(nodes);
		for (size_t i = 0; i < items.size(); i++)
			for (size_t j = i + 1; j < items.size(); j++)
			{
				long excluded = 0;
				for (size_t q = 0; q < c.base.size(); q++)
					for (int w = 0; w < WORDS; w++)
						excluded += __builtin_popcountll(c.covered[q][i][w] | c.covered[q][j][w]);
				best = max(best, excluded);
			}
		result["exact optimum on training queries, k = 2"] = (total - best) / (double)c.base.size();
		result["greedy on training queries, k = 2"] = evaluate(G, references, greedyCoverage(c, 2), train)["all"];
	}
	return result;
}

// 3. Without traffic: how many sample queries does greedy need?
row compareSampleSizes(const graph &G, const metric &free_flow, mt19937 &generator)
{
	vector<metric> references(1, free_flow);
	workload test = makeStatic(G, generator, 3000);
	row result;
	for (int size : { 10, 30, 100, 300, 1000 })
	{
		workload train = makeStatic(G, generator, size);
		vector<item> chosen = greedyCoverage(makeCoverage(G, references, allItems(1), train), 3);
		string name = to_string(size);
		result[string(5 - name.size(), ' ') + name + " queries"] = evaluate(G, references, chosen, test)["all"];
	}
	return result;
}

// 4. With traffic: does it help to choose the landmarks, and their reference metrics, for the traffic?
row compareTraffic(const graph &G, const metric &free_flow, mt19937 &generator)
{
	workload calm = makeStatic(G, generator, 400);
	workload train = makeTraffic(G, generator, 40, 400);
	workload test = makeTraffic(G, generator, 40, 3000);	// New days, never seen during the selection
	vector<metric> one(1, free_flow), several(1, free_flow);
	for (const string &type : { "morning", "evening" })
	{
		graph envelope;
		if (lowerEnvelope(train, type, envelope))
			several.push_back(makeMetric(envelope));
	}

	coverage for_calm = makeCoverage(G, one, allItems(1), calm);
	coverage for_traffic = makeCoverage(G, one, allItems(1), train);
	coverage for_metrics = makeCoverage(G, several, allItems(several.size()), train);
	row result;
	result["0 Dijkstra"] = dijkstraNodes(test);
	result["0 A* with the straight line only"] = evaluate(G, one, vector<item>(), test)["all"];
	result["0 A* with the exact free flow distance"] = evaluatePerfectFreeFlow(free_flow, test);
	for (int k : { 3, 6 })
	{
		string prefix = "k = " + to_string(k) + ", ";
		vector<item> chosen_calm = greedyCoverage(for_calm, k);
		map<string, double> a = evaluate(G, one, chosen_calm, test);
		map<string, double> b = evaluate(G, one, greedyCoverage(for_traffic, k), test);
		map<string, double> c = evaluate(G, several, greedyCoverage(for_metrics, k), test);
		result[prefix + "a chosen for free flow"] = a["all"];
		result[prefix + "b chosen for traffic"] = b["all"];
		result[prefix + "c chosen for traffic, several reference metrics"] = c["all"];
		result[prefix + "d as a, but distances recomputed for every scenario"] = evaluateRecomputed(G, chosen_calm, test);
		result[prefix + "difference b - a"] = b["all"] - a["all"];
		result[prefix + "difference c - a"] = c["all"] - a["all"];
		for (const string &type : { "off-peak", "morning", "evening", "incident" })
			if (a.count(type) != 0)
			{
				result[prefix + "only " + type + ": a"] = a[type];
				result[prefix + "only " + type + ": c"] = c[type];
			}
	}
	return result;
}

// The average weight of every edge over all scenarios of one type, or free flow if there are none
graph forecast(const graph &G, const workload &load, const string &type)
{
	graph result = G;
	for (size_t u = 0; u < G.size(); u++)
		for (size_t e = 0; e < G[u].adjacent_and_number.size(); e++)
		{
			double total = 0;
			int days = 0;
			for (size_t s = 0; s < load.scenarios.size(); s++)
				if (load.types[s] == type)
				{
					total += load.scenarios[s][u].adjacent_and_number[e].second;
					days++;
				}
			if (days > 0)
				result[u].adjacent_and_number[e].second = total / days;
		}
	return result;
}

// |label(u) - label(t)| is a valid and consistent estimate as soon as label(u) - label(v) <= w(u, v) for every edge.
// Lower the labels as little as possible until this holds, by a Dijkstra search that starts from the violated edges.
// This is the consistency procedure of Generalized Adaptive A* (Sun, Koenig and Yeoh, 2008), applied to landmarks.
// Returns the number of nodes that had to be changed.
int repair(const graph &G, vector<double> &label)
{
	priority_queue<neighbor_and_cost, vector<neighbor_and_cost>, cost_in_comparision> Heap;
	vector<char> changed(G.size(), false);
	auto relax = [&](int u)
	{
		for (const neighbor_and_cost &edge : G[u].adjacent_and_number)
			if (label[edge.first] > label[u] + edge.second + 1e-9)
			{
				label[edge.first] = label[u] + edge.second;
				changed[edge.first] = true;
				Heap.push(make_pair(edge.first, label[edge.first]));
			}
	};
	for (size_t u = 0; u < G.size(); u++)
		relax(u);
	while (!Heap.empty())
	{
		neighbor_and_cost top = Heap.top();
		Heap.pop();
		if (top.second <= label[top.first])
			relax(top.first);
	}
	return count_if(changed.begin(), changed.end(), [](char c) { return c != 0; });
}

// 5. With traffic: are forecast distances, repaired where the forecast was too high, as good as recomputed ones?
row compareRepair(const graph &G, const metric &free_flow, mt19937 &generator)
{
	const int k = 3;
	workload calm = makeStatic(G, generator, 400);
	workload train = makeTraffic(G, generator, 40, 1);
	workload test = makeTraffic(G, generator, 40, 3000);
	vector<metric> one(1, free_flow);
	vector<item> chosen = greedyCoverage(makeCoverage(G, one, allItems(1), calm), k);

	map<string, graph> forecasts;
	for (const string &type : { "off-peak", "morning", "evening" })
		forecasts[type] = forecast(G, train, type);
	forecasts["incident"] = forecasts["off-peak"];	// Incidents can't be foreseen

	row result;
	result["labels with a larger error after the repair"] = 0;
	vector<vector<vector<double> > > scaled, repaired;
	for (size_t s = 0; s < test.scenarios.size(); s++)
	{
		const graph &now = test.scenarios[s];
		const graph &expected = forecasts[test.types[s]];
		double scale = INFINITE_DISTANCE;
		for (size_t u = 0; u < now.size(); u++)
			for (size_t e = 0; e < now[u].adjacent_and_number.size(); e++)
				scale = min(scale, now[u].adjacent_and_number[e].second / expected[u].adjacent_and_number[e].second);

		scaled.push_back(vector<vector<double> >());
		repaired.push_back(vector<vector<double> >());
		for (const item &i : chosen)
		{
			vector<double> label;
			search(expected, i.z, NO_END, noEstimate, label);
			repaired[s].push_back(label);
			repair(now, repaired[s].back());

			// Proposition 2 of README.md: the repair never increases the largest error of a label
			vector<double> exact;
			search(now, i.z, NO_END, noEstimate, exact);
			double error_before = 0, error_after = 0;
			for (int u = 0; u < NUM_OF_VERTICES; u++)
			{
				error_before = max(error_before, abs(label[u] - exact[u]));
				error_after = max(error_after, abs(repaired[s].back()[u] - exact[u]));
			}
			result["labels with a larger error after the repair"] += error_after > error_before + EPSILON;
			for (double &x : label)
				x *= scale;
			scaled[s].push_back(label);
		}
	}

	auto evaluateLabels = [&](const vector<vector<vector<double> > > &labels, const string &name)
	{
		map<string, double> queries;
		row visited;
		for (const query &q : test.queries)
		{
			auto to_t = [&](int u)
			{
				double estimate = straightLine(G, u, q.end);
				for (const vector<double> &label : labels[q.scenario])
					estimate = max(estimate, abs(label[u] - label[q.end]));
				return estimate;
			};
			for (const string &type : { string("all"), test.types[q.scenario] })
				queries[type]++;
			for (int v = 0; v < NUM_OF_VERTICES; v++)
				if (v != q.end && q.dist[v] + to_t(v) <= q.dist[q.end] + EPSILON)
					for (const string &type : { string("all"), test.types[q.scenario] })
						visited[type]++;
			if (!sameLength(shortestPath(test.scenarios[q.scenario], q.start, q.end, to_t).length, q.dist[q.end]))
				result["wrong distance"]++;
		}
		for (const auto &entry : visited)
			result[(entry.first == "all" ? "" : "only " + entry.first + ": ") + name] = entry.second / queries[entry.first];
	};
	result["wrong distance"] = 0;
	result["0 Dijkstra"] = dijkstraNodes(test);
	result["0 A* with the straight line only"] = evaluate(G, one, vector<item>(), test)["all"];
	result["0 A* with the exact free flow distance"] = evaluatePerfectFreeFlow(free_flow, test);
	map<string, double> stale = evaluate(G, one, chosen, test);
	for (const auto &entry : stale)
		result[(entry.first == "all" ? "" : "only " + entry.first + ": ") + "a free flow distances"] = entry.second;
	evaluateLabels(scaled, "b forecast distances, scaled down");
	evaluateLabels(repaired, "c forecast distances, repaired");
	result["d distances recomputed for every scenario"] = evaluateRecomputed(G, chosen, test);

	// A lower forecast is violated less often, so the repair is cheaper, but the estimates are weaker
	for (int percent : { 100, 95, 90, 80, 70 })
	{
		string name = "forecast lowered to " + string(percent < 100 ? " " : "") + to_string(percent) + "%: ";
		vector<vector<vector<double> > > labels(test.scenarios.size());
		for (size_t s = 0; s < test.scenarios.size(); s++)
			for (const item &i : chosen)
			{
				vector<double> label;
				search(forecasts[test.types[s]], i.z, NO_END, noEstimate, label);
				for (double &x : label)
					x *= percent / 100.0;
				result[name + "nodes changed (%)"] += 100.0 * repair(test.scenarios[s], label) / NUM_OF_VERTICES / k / test.scenarios.size();
				labels[s].push_back(label);
			}
		double visited = 0;
		for (const query &q : test.queries)
			for (int v = 0; v < NUM_OF_VERTICES; v++)
			{
				double estimate = straightLine(G, v, q.end);
				for (const vector<double> &label : labels[q.scenario])
					estimate = max(estimate, abs(label[v] - label[q.end]));
				visited += v != q.end && q.dist[v] + estimate <= q.dist[q.end] + EPSILON;
			}
		result[name + "visited nodes"] = visited / test.queries.size();
	}
	return result;
}

// Run the replicates in parallel, and print the mean and its 95% confidence interval
template <typename Experiment>
void repeat(const string &title, Experiment experiment)
{
	vector<row> rows(REPLICATES);
	atomic<int> next(0);
	vector<thread> threads;
	for (unsigned int i = 0; i < min(8u, max(1u, thread::hardware_concurrency())); i++)
		threads.push_back(thread([&]()
		{
			for (int r = next++; r < REPLICATES; r = next++)
			{
				mt19937 generator(2026 + r);
				rows[r] = experiment(generator, r);
			}
		}));
	for (thread &t : threads)
		t.join();

	map<string, vector<double> > values;
	for (const row &r : rows)
		for (const auto &entry : r)
			values[entry.first].push_back(entry.second);
	cout << title << endl << string(title.size(), '-') << endl;
	for (const auto &entry : values)
	{
		double mean = 0, variance = 0;
		for (double x : entry.second)
			mean += x / entry.second.size();
		for (double x : entry.second)
			variance += (x - mean) * (x - mean) / max<size_t>(1, entry.second.size() - 1);
		cout << left << setw(62) << entry.first << right << fixed << setprecision(1) << setw(8) << mean
			<< "  +- " << setprecision(1) << 2.13 * sqrt(variance / entry.second.size()) << endl;
	}
	cout << endl;
}

int main()
{
	graph G = inputData("graph1000.txt");
	metric free_flow = makeMetric(G);
	cout << "Average number of visited nodes per query, and 95% confidence interval over " << REPLICATES << " replicates." << endl << endl;
	repeat("1. Check of the model against real A* searches (counts per replicate)", [&](mt19937 &g, int) { return checkModel(G, free_flow, g); });
	repeat("2. Objective of the selection, without traffic", [&](mt19937 &g, int r) { return compareObjectives(G, free_flow, g, r < 8); });
	repeat("3. Number of training queries, without traffic, k = 3", [&](mt19937 &g, int) { return compareSampleSizes(G, free_flow, g); });
	repeat("4. Selection with traffic", [&](mt19937 &g, int) { return compareTraffic(G, free_flow, g); });
	repeat("5. Forecast distances with traffic, k = 3", [&](mt19937 &g, int) { return compareRepair(G, free_flow, g); });
	return 0;
}
