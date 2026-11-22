#include<algorithm>
#include<chrono>
#include<cmath>
#include<iomanip>
#include<numeric>
#include<vector>
#include<iostream>

struct FullStats{
	double min, median, mean, max, stddev, iqr;
};


template<typename T>
inline void do_not_optimize(const T& val){
	asm volatile("" : : "r,m"(val) : "memory");
}

inline void print_stats_row(const std::string& field_name, const std::string& method, const FullStats& s) {
    std::cout << std::left  << std::setw(18) << field_name
              << std::left  << std::setw(10) << method
              << std::right << std::fixed << std::setprecision(1)
              << std::setw(11) << s.min
              << std::setw(11) << s.median
              << std::setw(11) << s.mean
              << std::setw(11) << s.max
              << std::setw(11) << s.stddev
              << std::setw(11) << s.iqr << "\n";
}



template<typename Func>
FullStats benchmark_full_stats(Func&& fn, std::size_t samples_count = 2000){
	std::vector<double> times;
	times.reserve(samples_count);

	//warmup
	for(std::size_t i = 0; i < 20; ++i) fn();

	for(std::size_t i = 0; i < samples_count; ++i){
		auto t0 = std::chrono::steady_clock::now();
		fn();
		auto t1 = std::chrono::steady_clock::now();
		times.push_back(std::chrono::duration<double, std::nano>(t1 - t0).count());
	}

	std::sort(times.begin(), times.end());

	double sum = std::accumulate(times.begin(), times.end(), 0.0);
	double mean = sum / samples_count;

	double sq_sum = 0.0;
	for(double v : times) sq_sum += (v - mean) * (v - mean);
	double stddev = std::sqrt(sq_sum / (samples_count - 1));

	auto percentile = [&](double p){
		std::size_t idx = static_cast<std::size_t>(p*(samples_count-1));
		return times[idx];
	};

	double q25 = percentile(0.25);
	double med = percentile(0.50);
	double q75 = percentile(0.75);

	return {
		times.front(), med, mean, times.back(), stddev, q75-q25
	};
}
