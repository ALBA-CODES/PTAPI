/*
 * PTAPI v2 - when the temperatures are updated: fixed interval, PT_UPDATE_AUTO
 * with setAutoUpdate(), and setUpdateCount(); getUpdateRounds() lists the rounds.
 *
 * The 8th argument of the constructor is the number of exchange proposals of
 * each pair between two updates of the temperatures. With the default
 * (sequential) exchange scheme every pair proposes once per round, so an
 * interval of 10 is an update every 10 rounds; with the even-odd scheme a pair
 * proposes every other round, so it is every 20 rounds.
 * With PT_UPDATE_AUTO (0) the API chooses: the first update happens after 10
 * proposals and each interval is twice the previous one (10, 20, 40, ...). The
 * ladder is corrected often at the beginning, when it is far from a good one,
 * and later with statistics of longer windows; there is one parameter less to tune.
 * setUpdateCount(k) instead spreads k updates evenly over the PTL, at rounds
 * j*PTL/(k+1): with k = 1 and PTL = 100 the ladder is updated once, at round 50.
 *
 *   g++ exampleAutoUpdate.cpp -std=c++17 -O3 -pthread -o exampleAutoUpdate
 */
#include "tsp.h"

int main(){
	TSP prob(100);
	bool ok = true;
	const int upType = 6;   // equal rejection rates; any type from 1 to 6 works the same way

	printf("interval          best   ladder after the run\n");
	for(int interval : {5, 20, 100, 500, PT_UPDATE_AUTO}){
		PT<solTSP> algo(1.0f, 60.0f, 10, 200, 2000, 1, upType, interval);   // linear ladder: a bad start
		algo.setSeed(11);
		solTSP s = algo.start(0, &prob);
		if(interval == PT_UPDATE_AUTO) printf("automatic      "); else printf("fixed, %-7d ", interval);
		printf("%7.0f  ", s.evalSol);
		for(double t : algo.getTemperatures()) printf(" %6.2f", t);
		printf("\n");
		ok = ok && prob.valid(s);
	}

	// the first interval and the growth factor can be changed
	PT<solTSP> algo(1.0f, 60.0f, 10, 200, 2000, 1, upType, PT_UPDATE_AUTO);
	algo.setAutoUpdate(50, 1.5);   // 50, 75, 113, ...
	algo.setSeed(11);
	solTSP s = algo.start(0, &prob);
	printf("automatic 50x1.5 %5.0f  ", s.evalSol);
	for(double t : algo.getTemperatures()) printf(" %6.2f", t);
	printf("\n");
	ok = ok && prob.valid(s);

	// a number of updates spread over the PTL (it replaces the 8th argument)
	for(int count : {1, 4, 19}){
		PT<solTSP> spread(1.0f, 60.0f, 10, 200, 2000, 1, upType, 50);
		spread.setUpdateCount(count);
		spread.setSeed(11);
		solTSP r = spread.start(0, &prob);
		printf("count %-2d        %6.0f  ", count, r.evalSol);
		for(double t : spread.getTemperatures()) printf(" %6.2f", t);
		printf("\n");
		ok = ok && prob.valid(r) && (int)spread.getUpdateRounds().size() == count;
	}

	// the rounds at which the ladder was updated, for each way of choosing them
	printf("\nrounds of the updates (PTL 2000):\n");
	auto show = [&](const char* name, int interval, int count, int scheme){
		PT<solTSP> a(1.0f, 60.0f, 10, 200, 2000, 1, upType, interval);
		if(count) a.setUpdateCount(count);
		a.setSwapScheme(scheme);
		a.setSeed(11);
		a.start(0, &prob);
		printf("   %-32s", name);
		const std::vector<int>& r = a.getUpdateRounds();
		for(size_t i = 0; i < r.size() && i < 8; ++i) printf(" %d", r[i]);
		printf(r.size() > 8 ? " ... (%zu updates)\n" : "   (%zu updates)\n", r.size());
		return r;
	};
	const std::vector<int> fixedSeq = show("fixed 250, sequential exchanges", 250, 0, PT_SWAP_SEQUENTIAL);
	const std::vector<int> fixedEO  = show("fixed 250, even-odd exchanges", 250, 0, PT_SWAP_EVEN_ODD);
	const std::vector<int> autoSeq  = show("automatic", PT_UPDATE_AUTO, 0, PT_SWAP_SEQUENTIAL);
	const std::vector<int> count3   = show("setUpdateCount(3), either scheme", 50, 3, PT_SWAP_EVEN_ODD);
	ok = ok && fixedSeq.size() == 7 && fixedSeq.front() == 250 && fixedEO.size() == 4 && fixedEO.front() == 499
	        && autoSeq.size() == 7 && autoSeq.front() == 10 && count3 == std::vector<int>({500, 1000, 1500});

	printf("\nOne run of each: to compare the options, average several seeds (see exampleExperiment).\n");
	return ok ? 0 : 1;
}
