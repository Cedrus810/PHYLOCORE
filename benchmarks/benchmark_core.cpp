#include "phylocore/phylocore.hpp"
#include "sha256.hpp"
#include "synthetic.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <limits>
#include <optional>
#include <random>
#include <stdexcept>
#include <string>
#include <string_view>
#include <thread>
#include <type_traits>
#include <utility>
#include <vector>

#ifdef __linux__
#include <sys/resource.h>
#endif

namespace fs = std::filesystem;
using namespace phylocore;

namespace {

struct Options {
  bool quick = false;
  std::size_t repeats = 1;
  fs::path output = "benchmark-results.json";
  std::optional<fs::path> csv_output;
};

struct DatasetInfo {
  std::string sha256;
  std::uint64_t seed = 0;
  double mutation_rate = 0.0;
  double missing_rate = 0.0;
};

struct CaseResult {
  std::string name;
  std::string group;
  std::size_t taxa = 0;
  std::size_t length = 0;
  std::size_t patterns = 0;
  std::size_t replicates = 0;
  std::size_t valid_replicates = 0;
  std::size_t failed_replicates = 0;
  std::size_t incremental_scores = 0;
  std::size_t exact_fallbacks = 0;
  std::size_t pruned_trees = 0;
  std::string alphabet;
  std::string model;
  std::uint64_t seed = 0;
  double mutation_rate = 0.0;
  double missing_rate = 0.0;
  std::string input_sha256;
  std::string result_sha256;
  std::vector<double> times_seconds;
  double peak_rss_kib = 0.0;
};

Options parse_options(int argc, char** argv) {
  Options options;
  for (int i = 1; i < argc; ++i) {
    const std::string token = argv[i];
    if (token == "--quick") {
      options.quick = true;
    } else if (token == "--repeats") {
      if (++i >= argc) throw std::runtime_error("missing value for --repeats");
      options.repeats = static_cast<std::size_t>(std::stoull(argv[i]));
      if (options.repeats == 0) throw std::runtime_error("--repeats must be positive");
    } else if (token == "--output") {
      if (++i >= argc) throw std::runtime_error("missing value for --output");
      options.output = argv[i];
    } else if (token == "--csv") {
      if (++i >= argc) throw std::runtime_error("missing value for --csv");
      options.csv_output = fs::path(argv[i]);
    } else if (token == "--help" || token == "-h") {
      std::cout << "usage: phylocore_benchmark [--quick] [--repeats N] "
                   "[--output FILE] [--csv FILE]\n";
      std::exit(0);
    } else {
      throw std::runtime_error("unknown option: " + token);
    }
  }
  return options;
}

double peak_rss_kib() {
#ifdef __linux__
  rusage usage{};
  if (getrusage(RUSAGE_SELF, &usage) == 0) return static_cast<double>(usage.ru_maxrss);
#endif
  return 0.0;
}

std::string cpu_model() {
#ifdef __linux__
  std::ifstream input("/proc/cpuinfo");
  std::string line;
  while (std::getline(input, line)) {
    if (line.starts_with("model name")) {
      const auto colon = line.find(':');
      if (colon != std::string::npos) {
        auto value = line.substr(colon + 1);
        const auto first = value.find_first_not_of(" \t");
        const auto last = value.find_last_not_of(" \t");
        if (first != std::string::npos) return value.substr(first, last - first + 1);
      }
    }
  }
#endif
  return "unknown";
}

std::string benchmark_build_type() {
#ifdef PHYLOCORE_BENCHMARK_BUILD_TYPE
  return PHYLOCORE_BENCHMARK_BUILD_TYPE;
#else
  return "unknown";
#endif
}

std::string benchmark_processor() {
#ifdef PHYLOCORE_BENCHMARK_SYSTEM_PROCESSOR
  return PHYLOCORE_BENCHMARK_SYSTEM_PROCESSOR;
#else
  return "unknown";
#endif
}

double median(std::vector<double> values) {
  std::sort(values.begin(), values.end());
  const auto middle = values.size() / 2;
  if (values.size() % 2 == 1) return values[middle];
  return 0.5 * (values[middle - 1] + values[middle]);
}

template <typename Function, typename Checksum,
          typename Annotate = std::function<void(CaseResult&,
                                                 const std::invoke_result_t<Function>&)>>
CaseResult run_case(const std::string& name,
                    const std::string& group,
                    const Alignment& alignment,
                    const SitePatternTable& patterns,
                    std::size_t replicates,
                    std::size_t repeats,
                    const DatasetInfo& dataset,
                    const std::string& model,
                    Function&& function,
                    Checksum&& checksum,
                    Annotate annotate = {}) {
  using Result = std::decay_t<std::invoke_result_t<Function>>;
  CaseResult result;
  result.name = name;
  result.group = group;
  result.taxa = alignment.taxa.size();
  result.length = alignment.length();
  result.patterns = patterns.patterns.size();
  result.replicates = replicates;
  result.alphabet = alignment.alphabet;
  result.model = model;
  result.seed = dataset.seed;
  result.mutation_rate = dataset.mutation_rate;
  result.missing_rate = dataset.missing_rate;
  result.input_sha256 = dataset.sha256;
  result.times_seconds.reserve(repeats);
  Result value;
  std::vector<double> times;
  for (std::size_t repeat = 0; repeat < repeats; ++repeat) {
    const auto start = std::chrono::steady_clock::now();
    value = function();
    const auto stop = std::chrono::steady_clock::now();
    times.push_back(std::chrono::duration<double>(stop - start).count());
  }
  result.times_seconds = std::move(times);
  result.result_sha256 = checksum(value);
  if (annotate) annotate(result, value);
  result.peak_rss_kib = peak_rss_kib();
  std::cout << name << ": " << median(result.times_seconds) << " s\n";
  return result;
}

std::string distance_checksum(const DistanceMatrix& matrix) {
  phylocore_bench::Sha256 sha;
  sha.update(matrix.model);
  for (std::size_t i = 0; i < matrix.size(); ++i) {
    for (std::size_t j = 0; j < matrix.size(); ++j) {
      const double value = matrix(i, j);
      sha.update(&value, sizeof(value));
    }
  }
  return sha.finish();
}

std::string tree_checksum(const Tree& tree) {
  return phylocore_bench::Sha256::hash(to_newick(tree));
}

struct FitOutput {
  FitResult result;
  Tree tree;
  std::size_t incremental_scores = 0;
  std::size_t exact_fallbacks = 0;
  std::size_t pruned_trees = 0;
};

std::string fit_checksum(const FitOutput& output) {
  phylocore_bench::Sha256 sha;
  sha.update(to_newick(output.tree));
  sha.update(&output.result.sum_squares, sizeof(output.result.sum_squares));
  sha.update(&output.result.objective, sizeof(output.result.objective));
  sha.update(&output.result.iterations, sizeof(output.result.iterations));
  return sha.finish();
}

struct BootstrapOutput {
  Tree consensus;
  std::size_t valid = 0;
  std::size_t failed = 0;
  std::string checksum;
};

BootstrapOutput run_bootstrap(const Alignment& alignment,
                              const SitePatternTable& patterns,
                              const std::string& model,
                              BuildMethod method,
                              std::size_t replicates,
                              std::uint64_t seed) {
  std::mt19937_64 rng(seed);
  std::vector<Tree> trees;
  trees.reserve(replicates);
  phylocore_bench::Sha256 sha;
  std::size_t failed = 0;
  for (std::size_t replicate = 0; replicate < replicates; ++replicate) {
    const auto weights = bootstrap_weights(patterns, rng);
    const auto matrix = compute_distance(patterns, model, weights);
    if (!matrix.finite()) {
      ++failed;
      continue;
    }
    auto tree = build_tree(matrix, alignment.taxa.labels(), method);
    tree.validate();
    sha.update(to_newick(tree));
    trees.push_back(std::move(tree));
  }
  if (trees.empty()) throw std::runtime_error("all bootstrap replicates failed");
  BootstrapOutput output;
  output.consensus = consensus_tree(trees);
  output.valid = trees.size();
  output.failed = failed;
  sha.update(&output.valid, sizeof(output.valid));
  sha.update(&output.failed, sizeof(output.failed));
  output.checksum = sha.finish();
  return output;
}

void add_distance_cases(const std::string& prefix,
                        const Alignment& alignment,
                        const SitePatternTable& patterns,
                        std::size_t repeats,
                        const DatasetInfo& dataset,
                        const std::vector<std::string>& models,
                        std::vector<CaseResult>& results) {
  for (const auto& model : models) {
    results.push_back(run_case(
        prefix + "_distance_" + model, "distance", alignment, patterns, 0, repeats,
        dataset, model, [&] { return compute_distance(patterns, model); },
        distance_checksum));
  }
}

void add_tree_cases(const std::string& prefix,
                    const Alignment& alignment,
                    const SitePatternTable& patterns,
                    std::size_t repeats,
                    const DatasetInfo& dataset,
                    std::vector<CaseResult>& results) {
  const auto matrix = compute_distance(patterns, "k80");
  results.push_back(run_case(
      prefix + "_nj", "tree", alignment, patterns, 0, repeats, dataset, "k80",
      [&] { return build_tree(matrix, alignment.taxa.labels(), BuildMethod::Nj); },
      tree_checksum));
  results.push_back(run_case(
      prefix + "_upgma", "tree", alignment, patterns, 0, repeats, dataset, "k80",
      [&] { return build_tree(matrix, alignment.taxa.labels(), BuildMethod::Upgma); },
      tree_checksum));
  results.push_back(run_case(
      prefix + "_bionj", "tree", alignment, patterns, 0, repeats, dataset, "k80",
      [&] { return build_tree(matrix, alignment.taxa.labels(), BuildMethod::Bionj); },
      tree_checksum));
  results.push_back(run_case(
      prefix + "_dynamic_nj", "tree", alignment, patterns, 0, repeats, dataset, "k80",
      [&] {
        return build_tree(matrix, alignment.taxa.labels(), BuildMethod::DynamicNj);
      },
      tree_checksum));
}

void add_fit_cases(const std::string& prefix,
                   const Alignment& alignment,
                   const SitePatternTable& patterns,
                   std::size_t repeats,
                   const DatasetInfo& dataset,
                   std::vector<CaseResult>& results) {
  const auto matrix = compute_distance(patterns, "k80");
  const auto base_tree = build_tree(matrix, alignment.taxa.labels(), BuildMethod::Nj);
  results.push_back(run_case(
      prefix + "_fit_lsqr", "fit", alignment, patterns, 0, repeats, dataset, "k80",
      [&] {
        FitOptions options;
        options.objective = FitObjective::LeastSquares;
        options.nonnegative = false;
        options.max_iterations = 2000;
        auto tree = base_tree;
        auto result = fit_branches(tree, matrix, alignment.taxa.labels(), options);
        return FitOutput{std::move(result), std::move(tree)};
      },
      fit_checksum));
  results.push_back(run_case(
      prefix + "_fit_nnls", "fit", alignment, patterns, 0, repeats, dataset, "k80",
      [&] {
        FitOptions options;
        options.objective = FitObjective::FitchMargoliash;
        options.nonnegative = true;
        options.max_iterations = 2000;
        auto tree = base_tree;
        auto result = fit_branches(tree, matrix, alignment.taxa.labels(), options);
        return FitOutput{std::move(result), std::move(tree)};
      },
      fit_checksum));
}

void add_search_case(const std::string& prefix,
                     const Alignment& alignment,
                     const SitePatternTable& patterns,
                     std::size_t repeats,
                     const DatasetInfo& dataset,
                     std::vector<CaseResult>& results) {
  const auto matrix = compute_distance(patterns, "k80");
  const auto start = build_tree(matrix, alignment.taxa.labels(), BuildMethod::Nj);
  results.push_back(run_case(
      prefix + "_nni_search", "fit", alignment, patterns, 0, repeats, dataset, "k80",
      [&] {
        auto found = nni_search(start, matrix, alignment.taxa.labels());
        return FitOutput{std::move(found.fit), std::move(found.tree), 0, 0, 0};
      },
      fit_checksum,
      [](CaseResult& output, const FitOutput& value) {
        output.incremental_scores = value.incremental_scores;
        output.exact_fallbacks = value.exact_fallbacks;
        output.pruned_trees = value.pruned_trees;
      }));
  results.push_back(run_case(
      prefix + "_nni_search_incremental", "fit", alignment, patterns, 0, repeats, dataset,
      "k80",
      [&] {
        auto found = nni_search_incremental(start, matrix, alignment.taxa.labels());
        return FitOutput{std::move(found.fit), std::move(found.tree),
                         found.incremental_scores, found.exact_fallbacks,
                         found.pruned_trees};
      },
      fit_checksum,
      [](CaseResult& output, const FitOutput& value) {
        output.incremental_scores = value.incremental_scores;
        output.exact_fallbacks = value.exact_fallbacks;
       output.pruned_trees = value.pruned_trees;
      }));
}

void add_spr_search_case(const std::string& prefix,
                         const Alignment& alignment,
                         const SitePatternTable& patterns,
                         std::size_t repeats,
                         const DatasetInfo& dataset,
                         std::vector<CaseResult>& results) {
  const auto matrix = compute_distance(patterns, "k80");
  const auto start = build_tree(matrix, alignment.taxa.labels(), BuildMethod::Nj);
  results.push_back(run_case(
      prefix + "_spr_search", "fit", alignment, patterns, 0, repeats, dataset, "k80",
      [&] {
        auto found = spr_search(start, matrix, alignment.taxa.labels());
        return FitOutput{std::move(found.fit), std::move(found.tree)};
      },
      fit_checksum));
  results.push_back(run_case(
      prefix + "_spr_search_incremental", "fit", alignment, patterns, 0, repeats, dataset,
      "k80",
      [&] {
        auto found = spr_search_incremental(start, matrix, alignment.taxa.labels());
        return FitOutput{std::move(found.fit), std::move(found.tree),
                         found.incremental_scores, found.exact_fallbacks,
                         found.pruned_trees};
      },
      fit_checksum,
      [](CaseResult& output, const FitOutput& value) {
        output.incremental_scores = value.incremental_scores;
        output.exact_fallbacks = value.exact_fallbacks;
        output.pruned_trees = value.pruned_trees;
      }));
}

void add_sparse_fit_case(const std::string& prefix,
                         const Alignment& alignment,
                         const SitePatternTable& patterns,
                         std::size_t repeats,
                         const DatasetInfo& dataset,
                         double missing_fraction,
                         std::vector<CaseResult>& results) {
  const auto matrix = compute_distance(patterns, "k80");
  const auto base_tree = build_tree(matrix, alignment.taxa.labels(), BuildMethod::Nj);
  auto sparse_matrix = matrix;
  std::mt19937_64 rng(dataset.seed + 0x9e3779b97f4a7c15ULL);
  std::uniform_real_distribution<double> unit(0.0, 1.0);
  for (std::size_t i = 0; i < sparse_matrix.size(); ++i) {
    for (std::size_t j = i + 1; j < sparse_matrix.size(); ++j) {
      if (unit(rng) < missing_fraction) {
        sparse_matrix(i, j) = std::numeric_limits<double>::quiet_NaN();
      }
    }
  }
  results.push_back(run_case(
      prefix + "_fit_sparse_nnls", "fit", alignment, patterns, 0, repeats, dataset, "k80",
      [&] {
        FitOptions options;
        options.objective = FitObjective::FitchMargoliash;
        options.nonnegative = true;
        options.max_iterations = 2000;
        auto tree = base_tree;
        auto result = fit_branches(tree, sparse_matrix, alignment.taxa.labels(), options);
        return FitOutput{std::move(result), std::move(tree)};
      },
      fit_checksum));
}

void add_bootstrap_case(const std::string& prefix,
                        const Alignment& alignment,
                        const SitePatternTable& patterns,
                        std::size_t repeats,
                        const DatasetInfo& dataset,
                        std::size_t replicates,
                        std::vector<CaseResult>& results) {
  results.push_back(run_case(
      prefix + "_bootstrap_nj", "bootstrap", alignment, patterns, replicates, repeats,
      dataset, "k80",
      [&] {
        return run_bootstrap(alignment, patterns, "k80", BuildMethod::Nj, replicates,
                             dataset.seed);
      },
      [](const BootstrapOutput& output) { return output.checksum; },
      [](CaseResult& case_result, const BootstrapOutput& output) {
        case_result.valid_replicates = output.valid;
        case_result.failed_replicates = output.failed;
      }));
}

std::string json_escape(std::string_view text) {
  std::string output;
  for (const char ch : text) {
    switch (ch) {
      case '"': output += "\\\""; break;
      case '\\': output += "\\\\"; break;
      case '\n': output += "\\n"; break;
      case '\r': output += "\\r"; break;
      case '\t': output += "\\t"; break;
      default: output += ch; break;
    }
  }
  return output;
}

void write_json(const fs::path& path,
                const Options& options,
                const std::vector<CaseResult>& results) {
  if (!path.parent_path().empty()) fs::create_directories(path.parent_path());
  std::ofstream output(path);
  if (!output) throw std::runtime_error("cannot write benchmark output: " + path.string());
  output << "{\n"
         << "  \"schema_version\": 1,\n"
         << "  \"phylocore_version\": \"" << kVersion << "\",\n"
         << "  \"suite\": \"" << (options.quick ? "quick" : "full") << "\",\n"
         << "  \"repeats\": " << options.repeats << ",\n"
         << "  \"environment\": {\n"
         << "    \"compiler\": \"" << json_escape(__VERSION__) << "\",\n"
         << "    \"build_type\": \"" << json_escape(benchmark_build_type()) << "\",\n"
         << "    \"processor\": \"" << json_escape(benchmark_processor()) << "\",\n"
         << "    \"cpu_model\": \"" << json_escape(cpu_model()) << "\",\n"
         << "    \"cplusplus\": " << __cplusplus << ",\n"
         << "    \"hardware_concurrency\": " << std::thread::hardware_concurrency() << "\n"
         << "  },\n"
         << "  \"cases\": [\n";
  for (std::size_t i = 0; i < results.size(); ++i) {
    const auto& result = results[i];
    output << "    {\n"
           << "      \"name\": \"" << json_escape(result.name) << "\",\n"
           << "      \"group\": \"" << json_escape(result.group) << "\",\n"
           << "      \"taxa\": " << result.taxa << ",\n"
           << "      \"length\": " << result.length << ",\n"
           << "      \"patterns\": " << result.patterns << ",\n"
           << "      \"replicates\": " << result.replicates << ",\n"
           << "      \"valid_replicates\": " << result.valid_replicates << ",\n"
           << "      \"failed_replicates\": " << result.failed_replicates << ",\n"
           << "      \"incremental_scores\": " << result.incremental_scores << ",\n"
           << "      \"exact_fallbacks\": " << result.exact_fallbacks << ",\n"
           << "      \"pruned_trees\": " << result.pruned_trees << ",\n"
           << "      \"alphabet\": \"" << json_escape(result.alphabet) << "\",\n"
           << "      \"model\": \"" << json_escape(result.model) << "\",\n"
           << "      \"seed\": " << result.seed << ",\n"
           << "      \"mutation_rate\": " << result.mutation_rate << ",\n"
           << "      \"missing_rate\": " << result.missing_rate << ",\n"
           << "      \"input_sha256\": \"" << result.input_sha256 << "\",\n"
           << "      \"result_sha256\": \"" << result.result_sha256 << "\",\n"
           << "      \"times_seconds\": [";
    for (std::size_t j = 0; j < result.times_seconds.size(); ++j) {
      if (j != 0) output << ", ";
      output << result.times_seconds[j];
    }
    output << "],\n"
           << "      \"median_seconds\": " << median(result.times_seconds) << ",\n"
           << "      \"peak_rss_kib\": " << result.peak_rss_kib << "\n"
           << "    }" << (i + 1 == results.size() ? "\n" : ",\n");
  }
  output << "  ]\n}\n";
}

std::string csv_escape(std::string_view text) {
  if (text.find_first_of(",\"\n\r") == std::string_view::npos) return std::string(text);
  std::string output = "\"";
  for (const char ch : text) {
    if (ch == '"') output += "\"\"";
    else output += ch;
  }
  output += '"';
  return output;
}

void write_csv(const fs::path& path, const std::vector<CaseResult>& results) {
  if (!path.parent_path().empty()) fs::create_directories(path.parent_path());
  std::ofstream output(path);
  if (!output) throw std::runtime_error("cannot write benchmark CSV: " + path.string());
  output << "name,group,taxa,length,patterns,replicates,valid_replicates,"
             "failed_replicates,incremental_scores,exact_fallbacks,pruned_trees,alphabet,model,seed,"
            "mutation_rate,missing_rate,input_sha256,result_sha256,median_seconds,"
            "times_seconds,peak_rss_kib,compiler,build_type,processor,cpu_model\n";
  for (const auto& result : results) {
    output << csv_escape(result.name) << ',' << csv_escape(result.group) << ','
           << result.taxa << ',' << result.length << ',' << result.patterns << ','
           << result.replicates << ',' << result.valid_replicates << ','
            << result.failed_replicates << ',' << result.incremental_scores << ','
             << result.exact_fallbacks << ',' << result.pruned_trees << ','
             << csv_escape(result.alphabet) << ','
           << csv_escape(result.model) << ',' << result.seed << ','
           << result.mutation_rate << ',' << result.missing_rate << ','
           << result.input_sha256 << ',' << result.result_sha256 << ','
           << median(result.times_seconds) << ',';
    for (std::size_t i = 0; i < result.times_seconds.size(); ++i) {
      if (i != 0) output << ';';
      output << result.times_seconds[i];
    }
    output << ',' << result.peak_rss_kib << ',' << csv_escape(__VERSION__) << ','
           << csv_escape(benchmark_build_type()) << ','
           << csv_escape(benchmark_processor()) << ',' << csv_escape(cpu_model()) << '\n';
  }
}

}  // namespace

int main(int argc, char** argv) {
  try {
    if (!phylocore_bench::sha256_self_test()) {
      throw std::runtime_error("SHA256 self-test failed");
    }
    const auto options = parse_options(argc, argv);
    std::vector<CaseResult> results;
    if (options.quick) {
      const auto dna = phylocore_bench::make_synthetic_alignment(
          64, 200, "dna", 0.05, 0.0, 20261224);
      const auto dna_patterns = compress_patterns(dna);
      const DatasetInfo dna_info{phylocore_bench::alignment_hash(dna), 20261224, 0.05, 0.0};
      add_distance_cases("dna_n64", dna, dna_patterns, options.repeats, dna_info,
                         {"p", "jc69", "k80", "f84", "tn93", "logdet"}, results);
      add_tree_cases("dna_n64", dna, dna_patterns, options.repeats, dna_info, results);
      add_fit_cases("dna_n64", dna, dna_patterns, options.repeats, dna_info, results);
      add_search_case("dna_n64", dna, dna_patterns, options.repeats, dna_info, results);
      add_sparse_fit_case("dna_n64", dna, dna_patterns, options.repeats, dna_info, 0.5,
                          results);
      add_bootstrap_case("dna_n64", dna, dna_patterns, options.repeats, dna_info, 2,
                         results);

      const auto spr_dna = phylocore_bench::make_synthetic_alignment(
          12, 200, "dna", 0.05, 0.0, 20261226);
      const auto spr_patterns = compress_patterns(spr_dna);
      const DatasetInfo spr_info{phylocore_bench::alignment_hash(spr_dna), 20261226, 0.05, 0.0};
      add_spr_search_case("dna_n12", spr_dna, spr_patterns, options.repeats, spr_info,
                          results);

      const auto protein = phylocore_bench::make_synthetic_alignment(
          32, 100, "protein", 0.05, 0.0, 20261225);
      const auto protein_patterns = compress_patterns(protein);
      const DatasetInfo protein_info{phylocore_bench::alignment_hash(protein), 20261225,
                                     0.05, 0.0};
      add_distance_cases("protein_n32", protein, protein_patterns, options.repeats,
                         protein_info, {"jtt", "pam"}, results);
    } else {
      const std::vector<std::size_t> sizes = {128, 512, 2048};
      for (const auto taxa : sizes) {
        const auto seed = static_cast<std::uint64_t>(20261224 + taxa);
        const auto dna = phylocore_bench::make_synthetic_alignment(
            taxa, 1000, "dna", 0.05, 0.0, seed);
        const auto patterns = compress_patterns(dna);
        const DatasetInfo dataset{phylocore_bench::alignment_hash(dna), seed, 0.05, 0.0};
        const std::string prefix = "dna_n" + std::to_string(taxa);
        const std::vector<std::string> models = taxa == 128
            ? std::vector<std::string>{"p", "jc69", "k80", "f84", "tn93", "logdet"}
            : std::vector<std::string>{"k80"};
        add_distance_cases(prefix, dna, patterns, options.repeats, dataset, models,
                           results);
        add_tree_cases(prefix, dna, patterns, options.repeats, dataset, results);
        if (taxa <= 512) {
          add_fit_cases(prefix, dna, patterns, options.repeats, dataset, results);
        }
        if (taxa == 512) {
          add_sparse_fit_case(prefix, dna, patterns, options.repeats, dataset, 0.8,
                              results);
        }
        if (taxa == 128) {
          add_search_case(prefix, dna, patterns, options.repeats, dataset, results);
          add_bootstrap_case(prefix, dna, patterns, options.repeats, dataset, 10,
                             results);
        }
      }

      const auto protein = phylocore_bench::make_synthetic_alignment(
          128, 500, "protein", 0.05, 0.0, 20261225);
      const auto protein_patterns = compress_patterns(protein);
      const DatasetInfo protein_info{phylocore_bench::alignment_hash(protein), 20261225,
                                     0.05, 0.0};
      add_distance_cases("protein_n128", protein, protein_patterns, options.repeats,
                         protein_info, {"jtt", "pam"}, results);
    }
    write_json(options.output, options, results);
    if (options.csv_output) write_csv(*options.csv_output, results);
    std::cout << "Wrote " << options.output << '\n';
    if (options.csv_output) std::cout << "Wrote " << *options.csv_output << '\n';
    return 0;
  } catch (const std::exception& error) {
    std::cerr << "phylocore_benchmark: error: " << error.what() << '\n';
    return 1;
  }
}
