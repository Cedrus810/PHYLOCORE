#include "phylocore/phylocore.hpp"
#include "phylocore/detail/sha256.hpp"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <initializer_list>
#include <map>
#include <random>
#include <stdexcept>
#include <string>
#include <string_view>
#include <sstream>
#include <vector>

namespace fs = std::filesystem;
using phylocore::Alignment;
using phylocore::BuildMethod;
using phylocore::ConsensusOptions;
using phylocore::DistanceMatrix;
using phylocore::Error;
using phylocore::SitePatternTable;
using phylocore::Tree;

namespace {

struct Arguments {
  std::string command;
  std::vector<std::string> positional;
  std::map<std::string, std::string> options;

  bool has(const std::string& key) const { return options.contains(key); }
  std::string get(const std::string& key, const std::string& fallback) const {
    const auto it = options.find(key);
    return it == options.end() ? fallback : it->second;
  }
};

Arguments parse(int argc, char** argv) {
  if (argc < 2) return {};
  Arguments result;
  result.command = argv[1];
  for (int i = 2; i < argc; ++i) {
    const std::string token = argv[i];
    if (token.starts_with("--")) {
      if (token == "--nonnegative") {
        result.options["nonnegative"] = "true";
        continue;
      }
      if (token == "--allow-negative") {
        result.options["nonnegative"] = "false";
        continue;
      }
      if (token == "--normalized") {
        result.options["normalized"] = "true";
        continue;
      }
      const auto equals = token.find('=');
      if (equals != std::string::npos) {
        result.options[token.substr(2, equals - 2)] = token.substr(equals + 1);
      } else {
        if (i + 1 >= argc) throw Error("missing value for " + token);
        result.options[token.substr(2)] = argv[++i];
      }
    } else {
      result.positional.push_back(token);
    }
  }
  return result;
}

std::size_t parse_size(const std::string& text, const std::string& name) {
  std::size_t value = 0;
  const auto result = std::from_chars(text.data(), text.data() + text.size(), value);
  if (result.ec != std::errc{} || result.ptr != text.data() + text.size() || value == 0) {
    throw Error("invalid positive integer for " + name + ": " + text);
  }
  return value;
}

std::uint64_t parse_seed(const std::string& text) {
  std::uint64_t value = 0;
  const auto result = std::from_chars(text.data(), text.data() + text.size(), value);
  if (result.ec != std::errc{} || result.ptr != text.data() + text.size()) {
    throw Error("invalid seed: " + text);
  }
  return value;
}

std::string alignment_hash(const Alignment& alignment) {
  std::string fasta;
  for (std::size_t i = 0; i < alignment.taxa.size(); ++i) {
    fasta += '>';
    fasta += alignment.taxa.label(i);
    fasta += '\n';
    fasta += alignment.sequences[i];
    fasta += '\n';
  }
  return phylocore::detail::Sha256::hash(fasta);
}

std::uint64_t replicate_seed(std::uint64_t seed, std::size_t replicate) {
  std::uint64_t value = seed + 0x9e3779b97f4a7c15ULL * (replicate + 1);
  value = (value ^ (value >> 30)) * 0xbf58476d1ce4e5b9ULL;
  value = (value ^ (value >> 27)) * 0x94d049bb133111ebULL;
  return value ^ (value >> 31);
}

void write_bootstrap_metadata(const fs::path& path,
                              const Alignment& alignment,
                              const SitePatternTable& patterns,
                              const std::string& model,
                              const std::string& method,
                              std::size_t replicates,
                              std::size_t valid,
                              std::size_t failed,
                              std::uint64_t seed,
                              const std::string& input_hash) {
  std::ofstream output(path);
  if (!output) throw Error("cannot write bootstrap metadata file");
  output << "{\n"
         << "  \"phylocore_version\": \"" << phylocore::kVersion << "\",\n"
         << "  \"model\": \"" << model << "\",\n"
         << "  \"method\": \"" << method << "\",\n"
         << "  \"replicates\": " << replicates << ",\n"
         << "  \"valid_replicates\": " << valid << ",\n"
         << "  \"failed_replicates\": " << failed << ",\n"
         << "  \"seed\": " << seed << ",\n"
         << "  \"input_sha256\": \"" << input_hash << "\",\n"
         << "  \"taxa\": " << alignment.taxa.size() << ",\n"
         << "  \"length\": " << alignment.length() << ",\n"
         << "  \"patterns\": " << patterns.patterns.size() << "\n"
         << "}\n";
}

double parse_double(const std::string& text, const std::string& name) {
  double value = 0.0;
  const auto result = std::from_chars(text.data(), text.data() + text.size(), value);
  if (result.ec != std::errc{} || result.ptr != text.data() + text.size() || !std::isfinite(value)) {
    throw Error("invalid finite number for " + name + ": " + text);
  }
  return value;
}

BuildMethod parse_method(const std::string& method) {
  if (method == "nj") return BuildMethod::Nj;
  if (method == "dynamic-nj") return BuildMethod::DynamicNj;
  if (method == "bionj") return BuildMethod::Bionj;
  if (method == "upgma") return BuildMethod::Upgma;
  throw Error("unsupported tree method: " + method);
}

phylocore::TreeDistanceMetric parse_tree_metric(const std::string& metric) {
  if (metric == "rf") return phylocore::TreeDistanceMetric::RobinsonFoulds;
  if (metric == "weighted-rf") {
    return phylocore::TreeDistanceMetric::WeightedRobinsonFoulds;
  }
  throw Error("unsupported tree distance metric: " + metric);
}

bool parse_bool(const std::string& text, const std::string& name) {
  if (text == "true") return true;
  if (text == "false") return false;
  throw Error("invalid boolean for " + name + ": " + text);
}

std::string mask_hex(const std::vector<std::uint64_t>& mask) {
  std::ostringstream output;
  output << std::hex << std::setfill('0');
  for (auto it = mask.rbegin(); it != mask.rend(); ++it) {
    output << std::setw(16) << *it;
  }
  return output.str();
}

void write_split_support(const fs::path& path,
                         const Tree& reference,
                         const std::vector<phylocore::Split>& support) {
  std::ofstream output(path);
  if (!output) throw Error("cannot write split support file");
  output << "# phylocore_split_support v1\n# taxa";
  for (const auto& label : reference.taxon_labels) {
    output << '\t' << label.value();
  }
  output << "\nindex\tsupport\tmean_length\tmask_hex\n";
  for (std::size_t i = 0; i < support.size(); ++i) {
    output << i << '\t' << support[i].support << '\t' << support[i].mean_length
           << '\t' << mask_hex(support[i].mask) << '\n';
  }
}

void require_positionals(const Arguments& args, std::size_t count) {
  if (args.positional.size() != count) {
    throw Error("expected " + std::to_string(count) + " positional argument(s), got " +
                std::to_string(args.positional.size()));
  }
}

void validate_options(const Arguments& args,
                      std::initializer_list<std::string_view> allowed) {
  for (const auto& [name, value] : args.options) {
    (void)value;
    if (std::find(allowed.begin(), allowed.end(), name) == allowed.end()) {
      throw Error("unknown option for " + args.command + ": --" + name);
    }
  }
}

int run_distance(const Arguments& args) {
  require_positionals(args, 1);
  const auto alignment = phylocore::read_alignment(args.positional[0], args.get("alphabet", "dna"));
  const auto matrix = phylocore::compute_distance(alignment, args.get("model", "k80"));
  if (!matrix.finite()) {
    throw Error("distance matrix contains undefined or saturated distances");
  }
  phylocore::write_distance_matrix(matrix, alignment.taxa.labels(),
                                   args.get("output", "distances.txt"));
  std::cout << "Wrote " << matrix.size() << " x " << matrix.size() << ' '
            << matrix.model << " distance matrix\n";
  return 0;
}

int run_build(const Arguments& args) {
  require_positionals(args, 1);
  const auto [matrix, labels] = phylocore::read_labeled_distance_matrix(args.positional[0]);
  const auto tree = phylocore::build_tree(matrix, labels, parse_method(args.get("method", "nj")));
  phylocore::write_newick(tree, args.get("output", "tree.nwk"));
  std::cout << "Wrote Newick tree for " << tree.taxon_count() << " taxa\n";
  return 0;
}

int run_bootstrap(const Arguments& args) {
  require_positionals(args, 1);
  const auto alignment = phylocore::read_alignment(args.positional[0], args.get("alphabet", "dna"));
  const auto patterns = phylocore::compress_patterns(alignment);
  const auto replicates = parse_size(args.get("replicates", "100"), "replicates");
  const auto seed = parse_seed(args.get("seed", "42"));
  const auto method_name = args.get("method", "nj");
  const auto method = parse_method(method_name);
  const auto model = args.get("model", "k80");
  const fs::path output_dir = args.get("output-dir", "result");
  fs::create_directories(output_dir);

  phylocore::TreeEnsembleAccumulator accumulator;
  std::ofstream tree_output(output_dir / "trees.nwk");
  if (!tree_output) throw Error("cannot write bootstrap tree file");
  std::size_t failed = 0;
  for (std::size_t replicate = 0; replicate < replicates; ++replicate) {
    std::mt19937_64 rng(replicate_seed(seed, replicate));
    const auto weights = phylocore::bootstrap_weights(patterns, rng);
    DistanceMatrix matrix;
    try {
      matrix = phylocore::compute_distance(patterns, model, weights);
    } catch (const phylocore::UndefinedDistanceError&) {
      ++failed;
      continue;
    }
    if (!matrix.finite()) {
      ++failed;
      continue;
    }
    auto tree = phylocore::build_tree(matrix, alignment.taxa.labels(), method);
    tree.validate();
    tree_output << phylocore::to_newick(tree);
    accumulator.add(tree);
  }
  tree_output.close();
  if (!tree_output) throw Error("failed while writing bootstrap trees");
  const auto input_hash = alignment_hash(alignment);
  write_bootstrap_metadata(output_dir / "metadata.json", alignment, patterns, model,
                           method_name, replicates, accumulator.tree_count(), failed,
                           seed, input_hash);
  if (accumulator.tree_count() == 0) {
    throw Error("all bootstrap replicates produced undefined distances");
  }
  const auto consensus = accumulator.consensus();
  phylocore::write_newick(consensus, output_dir / "consensus.nwk");
  write_split_support(output_dir / "support.tsv", consensus, accumulator.split_support());
  std::cout << "Wrote " << accumulator.tree_count() << " bootstrap trees to "
            << output_dir / "trees.nwk"
            << " (failed=" << failed << ", seed=" << seed << ")\n";
  return 0;
}

int run_consensus(const Arguments& args) {
  require_positionals(args, 1);
  const auto trees = phylocore::read_newick_ensemble(args.positional[0]);
  ConsensusOptions options;
  const auto method = args.get("method", "majority");
  if (method == "majority") options.method = ConsensusOptions::Method::Majority;
  else if (method == "strict") options.method = ConsensusOptions::Method::Strict;
  else throw Error("unsupported consensus method: " + method);
  phylocore::TreeEnsembleAccumulator accumulator;
  for (const auto& tree : trees) accumulator.add(tree);
  const auto consensus = accumulator.consensus(options);
  phylocore::write_newick(consensus, args.get("output", "consensus.nwk"));
  if (args.has("support-output")) {
    write_split_support(args.get("support-output", ""), trees.front(),
                        accumulator.split_support());
  }
  std::cout << "Wrote " << method << " consensus of " << trees.size() << " trees\n";
  return 0;
}

int run_treedist(const Arguments& args) {
  require_positionals(args, 1);
  const auto trees = phylocore::read_newick_ensemble(args.positional[0]);
  const auto metric = parse_tree_metric(args.get("metric", "rf"));
  const bool normalized = parse_bool(args.get("normalized", "false"), "normalized");
  const auto matrix = phylocore::tree_distance_matrix(trees, metric, normalized);
  std::vector<std::string> labels;
  labels.reserve(trees.size());
  for (std::size_t i = 0; i < trees.size(); ++i) {
    labels.push_back("tree" + std::to_string(i));
  }

  phylocore::write_distance_matrix(matrix, labels, args.get("output", "treedist.txt"));
  std::cout << "Wrote " << matrix.size() << " x " << matrix.size() << ' '
            << matrix.model << " distance matrix\n";
  return 0;
}

int run_fit(const Arguments& args) {
  require_positionals(args, 1);
  if (!args.has("distances")) throw Error("fit requires --distances FILE");
  auto tree = phylocore::read_newick(args.positional[0]);
  const auto [distances, labels] = phylocore::read_labeled_distance_matrix(args.get("distances", ""));
  phylocore::FitOptions options;
  const auto objective = args.get("objective", "fitch-margoliash");
  if (objective == "least-squares") options.objective = phylocore::FitObjective::LeastSquares;
  else if (objective == "fitch-margoliash") options.objective = phylocore::FitObjective::FitchMargoliash;
  else throw Error("unsupported fit objective: " + objective);
  options.power = parse_double(args.get("power", "2"), "power");
  options.nonnegative = args.get("nonnegative", "true") != "false";
  options.max_iterations = parse_size(args.get("max-iterations", "10000"), "max-iterations");
  options.tolerance = parse_double(args.get("tolerance", "1e-10"), "tolerance");
  options.kkt_tolerance = parse_double(args.get("kkt-tolerance", "1e-8"), "kkt-tolerance");
  const auto search = args.get("search", "none");
  if (search != "none" && search != "nni" && search != "spr") {
    throw Error("unsupported topology search: " + search);
  }
  phylocore::FitResult result;
  if (search == "nni") {
    auto found = phylocore::nni_search_incremental(tree, distances, labels, options);
    tree = std::move(found.tree);
    result = std::move(found.fit);
    std::cout << "NNI search: initial_sum_squares=" << found.initial_sum_squares
              << " accepted_moves=" << found.accepted_moves
              << " evaluated_trees=" << found.evaluated_trees
              << " incremental_scores=" << found.incremental_scores
              << " pruned_trees=" << found.pruned_trees
              << " exact_fallbacks=" << found.exact_fallbacks
              << " local_optimum=" << (found.local_optimum ? "yes" : "no") << '\n';
  } else if (search == "spr") {
    auto found = phylocore::spr_search_incremental(tree, distances, labels, options);
    tree = std::move(found.tree);
    result = std::move(found.fit);
    std::cout << "SPR search: initial_sum_squares=" << found.initial_sum_squares
              << " accepted_moves=" << found.accepted_moves
              << " evaluated_trees=" << found.evaluated_trees
              << " incremental_scores=" << found.incremental_scores
              << " pruned_trees=" << found.pruned_trees
              << " exact_fallbacks=" << found.exact_fallbacks
              << " local_optimum=" << (found.local_optimum ? "yes" : "no") << '\n';
  } else {
    result = phylocore::fit_branches(tree, distances, labels, options);
  }
  phylocore::write_newick(tree, args.get("output", "fitted.nwk"));
  std::cout << "Fitted " << tree.taxon_count() << " taxa: sum_squares=" << result.sum_squares
            << " iterations=" << result.iterations << " kkt=" << result.kkt_residual
            << " observations=" << result.observations
            << " converged=" << (result.converged ? "yes" : "no") << '\n';
  return result.converged ? 0 : 2;
}

void print_help() {
  std::cout
      << "PHYLOCORE " << phylocore::kVersion
      << " - CPU phylogenetic distance and tree toolkit\n\n"
      << "Usage:\n"
      << "  phylocore distance INPUT [--alphabet dna|rna|protein] [--model p|jc69|k80|phylip-k80|f84|tn93|logdet|jtt|pam] [--output FILE]\n"
      << "  phylocore build DISTANCES [--method nj|dynamic-nj|bionj|upgma] [--output FILE]\n"
      << "  phylocore bootstrap INPUT [--alphabet dna|rna|protein] [--model p|jc69|k80|phylip-k80|f84|tn93|logdet|jtt|pam] [--method nj|dynamic-nj|bionj|upgma]\n"
      << "                      [--replicates N] [--seed N] [--output-dir DIR]\n"
      << "  phylocore consensus TREES [--method majority|strict] [--output FILE]\n"
      << "                       [--support-output FILE]\n"
      << "  phylocore treedist TREES [--metric rf|weighted-rf] [--normalized] [--output FILE]\n"
      << "  phylocore fit TREE --distances DISTANCES [--objective least-squares|fitch-margoliash]\n"
      << "                 [--power N] [--nonnegative|--allow-negative] [--search none|nni|spr] [--output FILE]\n";
}

}  // namespace

int main(int argc, char** argv) {
  try {
    if (argc < 2 || std::string(argv[1]) == "--help" || std::string(argv[1]) == "-h") {
      print_help();
      return argc < 2 ? 1 : 0;
    }
    if (std::string(argv[1]) == "--version") {
      std::cout << "PHYLOCORE " << phylocore::kVersion << '\n';
      return 0;
    }
    const auto args = parse(argc, argv);
    if (args.command == "distance") {
      validate_options(args, {"alphabet", "model", "output"});
      return run_distance(args);
    }
    if (args.command == "build") {
      validate_options(args, {"method", "output"});
      return run_build(args);
    }
    if (args.command == "bootstrap") {
      validate_options(args,
                       {"alphabet", "model", "method", "replicates", "seed", "output-dir"});
      return run_bootstrap(args);
    }
    if (args.command == "consensus") {
      validate_options(args, {"method", "output", "support-output"});
      return run_consensus(args);
    }
    if (args.command == "treedist") {
      validate_options(args, {"metric", "normalized", "output"});
      return run_treedist(args);
    }
    if (args.command == "fit") {
      validate_options(args,
                       {"distances", "objective", "power", "nonnegative", "search", "max-iterations",
                        "tolerance", "kkt-tolerance", "output"});
      return run_fit(args);
    }
    throw Error("unknown command: " + args.command);
  } catch (const std::exception& error) {
    std::cerr << "phylocore: error: " << error.what() << '\n';
    return 1;
  }
}
