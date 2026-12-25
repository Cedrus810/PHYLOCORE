#include "phylocore/io.hpp"

#include <algorithm>
#include <cerrno>
#include <chrono>
#include <cmath>
#include <csignal>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <random>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

#include <fcntl.h>
#include <sys/wait.h>
#include <unistd.h>

namespace fs = std::filesystem;
using phylocore::DistanceMatrix;
using phylocore::Tree;

namespace {

const char* kInput = R"INPUT(4 20
a         ACGTACGTACGTACGTACGT
b         ACGTACGTACGTACGTACGA
c         ACGTACGTACGTACGTTCGT
d         ACGTTCGTACGTACGTTCGA
)INPUT";

// Purine-rich: these frequencies cannot support ti/tv = 2.
const char* kSkewedInput = R"INPUT(3 40
a         GGAAGCGAAGGGAGGAGTGGAGGGAAAGGCAGAGGAGAGG
b         GGAAGAGAAGGGAGAAGTAGGGGGGAAGGCAGAGGAAGGG
c         AGAAGAGAGGGGAGAAGTGGAGGGAAGGGCAGAGGAGAGG
)INPUT";

// Three interleaved blocks, U instead of T, no indentation in the last block.
const char* kWrappedInput = R"INPUT(3 36
a         ACGUACGUACGU
b         ACGUACGAACGU
c         ACGUUCGUACGA

          UUGCACGGAUCA
          UUGCACGCAUCA
          UAGCACGGAUGA

GGAUCCAUGCAA
GGAUCGAUGCAA
GCAUCCAUGGAA
)INPUT";

const char* kProteinInput = R"INPUT(4 17
a         ARNDCQEGHILKMFPST
b         ARNDBQEGHILKMFPST
c         ARNDZQEGHILKMFPST
d         ARNDCQEGHILKMFPST
)INPUT";

void write_text(const fs::path& path, const std::string& text) {
  std::ofstream output(path);
  if (!output) throw std::runtime_error("cannot write file: " + path.string());
  output << text;
  if (!output) throw std::runtime_error("failed while writing file: " + path.string());
}

void run_process(const std::vector<std::string>& arguments,
                 const fs::path& cwd,
                 const std::string& standard_input,
                 const fs::path& log_path) {
  int input_pipe[2];
  if (pipe(input_pipe) != 0) throw std::runtime_error("pipe failed");

  const int log_fd = open(log_path.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0666);
  if (log_fd < 0) {
    close(input_pipe[0]);
    close(input_pipe[1]);
    throw std::runtime_error("cannot open log file: " + log_path.string());
  }

  const pid_t child = fork();
  if (child < 0) {
    close(input_pipe[0]);
    close(input_pipe[1]);
    close(log_fd);
    throw std::runtime_error("fork failed");
  }
  if (child == 0) {
    dup2(input_pipe[0], STDIN_FILENO);
    dup2(log_fd, STDOUT_FILENO);
    dup2(log_fd, STDERR_FILENO);
    close(input_pipe[0]);
    close(input_pipe[1]);
    close(log_fd);
    if (chdir(cwd.c_str()) != 0) _exit(126);
    std::vector<char*> argv;
    for (const auto& argument : arguments) argv.push_back(const_cast<char*>(argument.c_str()));
    argv.push_back(nullptr);
    execv(argv[0], argv.data());
    _exit(127);
  }

  close(input_pipe[0]);
  close(log_fd);
  std::size_t written = 0;
  while (written < standard_input.size()) {
    const auto count = write(input_pipe[1], standard_input.data() + written,
                             standard_input.size() - written);
    if (count < 0) {
      if (errno == EINTR) continue;
      break;
    }
    written += static_cast<std::size_t>(count);
  }
  close(input_pipe[1]);

  int status = 0;
  while (waitpid(child, &status, 0) < 0) {
    if (errno != EINTR) throw std::runtime_error("waitpid failed");
  }
  if (!WIFEXITED(status) || WEXITSTATUS(status) != 0) {
    std::ifstream log(log_path);
    std::string details((std::istreambuf_iterator<char>(log)), std::istreambuf_iterator<char>());
    throw std::runtime_error("command failed: " + arguments.front() + "\n" + details);
  }
}

struct TempDir {
  fs::path path;
  TempDir() {
    const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
    path = fs::temp_directory_path() / ("phylocore-differential-" + std::to_string(stamp));
    fs::create_directories(path);
  }
  ~TempDir() {
    std::error_code error;
    fs::remove_all(path, error);
  }
};

void compare_matrices(const fs::path& upstream, const fs::path& core, const std::string& name) {
  const auto [upstream_matrix, upstream_labels] = phylocore::read_labeled_distance_matrix(upstream);
  const auto [core_matrix, core_labels] = phylocore::read_labeled_distance_matrix(core);
  if (upstream_labels != core_labels) throw std::runtime_error(name + ": taxon labels/order differ");
  double delta = 0.0;
  for (std::size_t i = 0; i < upstream_matrix.size(); ++i) {
    for (std::size_t j = 0; j < upstream_matrix.size(); ++j) {
      delta = std::max(delta, std::abs(upstream_matrix(i, j) - core_matrix(i, j)));
    }
  }
  if (delta > 5.1e-7) {
    throw std::runtime_error(name + ": maximum absolute difference " + std::to_string(delta) +
                             " exceeds tolerance");
  }
  std::cout << name << ": max_abs_delta=" << delta << '\n';
}

std::map<std::pair<std::string, std::string>, double> tree_path_lengths(const fs::path& path) {
  const auto tree = phylocore::read_newick(path);
  std::map<std::string, int> node_by_label;
  for (std::size_t taxon = 0; taxon < tree.taxon_count(); ++taxon) {
    node_by_label.emplace(tree.taxon_labels[taxon].value(), tree.taxon_node(taxon));
  }
  std::map<std::pair<std::string, std::string>, double> result;
  for (const auto& [source_label, source] : node_by_label) {
    std::vector<double> distance(tree.adjacency.size(), -1.0);
    std::vector<int> queue{source};
    distance[source] = 0.0;
    for (std::size_t cursor = 0; cursor < queue.size(); ++cursor) {
      const int node = queue[cursor];
      for (const auto& [neighbor, edge_id] : tree.adjacency[node]) {
        if (distance[neighbor] >= 0.0) continue;
        distance[neighbor] = distance[node] + tree.edges[edge_id].length;
        queue.push_back(neighbor);
      }
    }
    for (const auto& [target_label, target] : node_by_label) {
      if (source_label == target_label) continue;
      const auto pair = std::minmax(source_label, target_label);
      result.emplace(std::make_pair(pair.first, pair.second), distance[target]);
    }
  }
  return result;
}

void compare_trees(const fs::path& upstream, const fs::path& core, const std::string& name,
                   double tolerance = 2e-5) {
  const auto upstream_lengths = tree_path_lengths(upstream);
  const auto core_lengths = tree_path_lengths(core);
  if (upstream_lengths.size() != core_lengths.size()) {
    throw std::runtime_error(name + ": pairwise path counts differ");
  }
  double delta = 0.0;
  for (const auto& [pair, length] : upstream_lengths) {
    const auto it = core_lengths.find(pair);
    if (it == core_lengths.end()) throw std::runtime_error(name + ": taxon pair missing");
    delta = std::max(delta, std::abs(length - it->second));
  }
  // PHYLIP prints five decimals; a path can sum three rounded branches.
  if (delta > tolerance) {
    throw std::runtime_error(name + ": maximum path-length difference " + std::to_string(delta) +
                             " exceeds tolerance");
  }
  std::cout << name << ": max_path_delta=" << delta << '\n';
}

std::string random_alignment(std::size_t taxa, std::size_t sites, unsigned seed) {
  std::mt19937 rng(seed);
  std::string ancestor;
  for (std::size_t i = 0; i < sites; ++i) ancestor.push_back("ACGT"[rng() % 4]);
  std::vector<std::string> sequences{ancestor};
  while (sequences.size() < taxa) {
    const std::size_t parent = rng() % sequences.size();
    auto left = sequences[parent];
    auto right = sequences[parent];
    for (auto* sequence : {&left, &right}) {
      const unsigned rate = 4 + rng() % 12;  // percent
      for (auto& state : *sequence) {
        if (rng() % 100 < rate) state = "ACGT"[rng() % 4];
      }
    }
    sequences[parent] = left;
    sequences.push_back(right);
  }
  std::ostringstream output;
  for (std::size_t i = 0; i < taxa; ++i) output << ">t" << i << '\n' << sequences[i] << '\n';
  return output.str();
}

double parse_number_after(const fs::path& path, const std::string& marker) {
  std::ifstream input(path);
  if (!input) throw std::runtime_error("cannot open numeric output: " + path.string());
  std::ostringstream buffer;
  buffer << input.rdbuf();
  const std::string text = buffer.str();
  const auto position = text.rfind(marker);
  if (position == std::string::npos) throw std::runtime_error("numeric marker not found in " + path.string());
  const auto equals = text.find('=', position);
  if (equals == std::string::npos) throw std::runtime_error("numeric separator not found in " + path.string());
  return std::stod(text.substr(equals + 1));
}

}  // namespace

int main(int argc, char** argv) {
  if (argc != 3) {
    std::cerr << "usage: " << argv[0] << " /path/to/phylocore /path/to/phylip/exe\n";
    return 2;
  }
  std::signal(SIGPIPE, SIG_IGN);
  const fs::path core = fs::absolute(argv[1]);
  const fs::path phylip_exe = fs::absolute(argv[2]);
  for (const auto& required : {core, phylip_exe / "dnadist", phylip_exe / "protdist",
                               phylip_exe / "neighbor", phylip_exe / "fitch"}) {
    if (!fs::exists(required)) {
      std::cerr << "missing executable: " << required << '\n';
      return 2;
    }
  }

  try {
    TempDir temp;
    const auto input = temp.path / "input.phy";
    write_text(input, kInput);

    for (const auto& [name, answers] : std::vector<std::pair<std::string, std::string>>{
             {"f84", "I\nY\n"},
             {"phylip-k80", "I\nD\nY\n"},
             {"jc69", "I\nD\nD\nY\n"},
             {"logdet", "I\nD\nD\nD\nY\n"}}) {
      const auto upstream_dir = temp.path / ("upstream-" + name);
      fs::create_directories(upstream_dir);
      fs::copy_file(input, upstream_dir / "infile");
      run_process({(phylip_exe / "dnadist").string()}, upstream_dir, answers,
                  upstream_dir / "run.log");
      const auto core_matrix = temp.path / ("core-" + name + ".txt");
      run_process({core.string(), "distance", input.string(), "--model", name,
                   "--output", core_matrix.string()},
                  temp.path, "", temp.path / ("core-" + name + ".log"));
      compare_matrices(upstream_dir / "outfile", core_matrix, name);
    }

    for (const auto& [name, text, model, answers] :
         std::vector<std::tuple<std::string, std::string, std::string, std::string>>{
             {"f84-reset-ratio", kSkewedInput, "f84", "I\nY\n"},
             {"jc69-wrapped-rna", kWrappedInput, "jc69", "D\nD\nY\n"}}) {
      const auto upstream_dir = temp.path / ("upstream-" + name);
      fs::create_directories(upstream_dir);
      write_text(upstream_dir / "infile", text);
      run_process({(phylip_exe / "dnadist").string()}, upstream_dir, answers,
                  upstream_dir / "run.log");
      const auto matrix = temp.path / ("core-" + name + ".txt");
      run_process({core.string(), "distance", (upstream_dir / "infile").string(), "--model",
                   model, "--output", matrix.string()},
                  temp.path, "", temp.path / ("core-" + name + ".log"));
      compare_matrices(upstream_dir / "outfile", matrix, name);
    }

    const auto protein_input = temp.path / "protein.phy";
    write_text(protein_input, kProteinInput);
    for (const auto& [name, answers] : std::vector<std::pair<std::string, std::string>>{
             {"jtt", "I\nY\n"}, {"pam", "I\nP\nP\nY\n"}}) {
      const auto upstream_dir = temp.path / ("upstream-" + name);
      fs::create_directories(upstream_dir);
      fs::copy_file(protein_input, upstream_dir / "infile");
      run_process({(phylip_exe / "protdist").string()}, upstream_dir, answers,
                  upstream_dir / "run.log");
      const auto core_matrix = temp.path / ("core-" + name + ".txt");
      run_process({core.string(), "distance", protein_input.string(), "--alphabet", "protein",
                   "--model", name, "--output", core_matrix.string()},
                  temp.path, "", temp.path / ("core-" + name + ".log"));
      compare_matrices(upstream_dir / "outfile", core_matrix, name);
    }

    const auto core_matrix = temp.path / "core-phylip-k80.txt";
    for (const auto& [method, answers] : std::vector<std::pair<std::string, std::string>>{
             {"nj", "Y\n"}, {"upgma", "N\nY\n"}}) {
      const auto upstream_dir = temp.path / ("upstream-" + method);
      fs::create_directories(upstream_dir);
      fs::copy_file(core_matrix, upstream_dir / "infile");
      run_process({(phylip_exe / "neighbor").string()}, upstream_dir, answers,
                  upstream_dir / "run.log");
      const auto core_tree = temp.path / ("core-" + method + ".nwk");
      run_process({core.string(), "build", core_matrix.string(), "--method", method,
                   "--output", core_tree.string()},
                  temp.path, "", temp.path / ("core-" + method + ".log"));
      compare_trees(upstream_dir / "outtree", core_tree, method == "nj" ? "NJ" : "UPGMA");
    }

    const auto fitch_dir = temp.path / "upstream-fitch";
    fs::create_directories(fitch_dir);
    fs::copy_file(core_matrix, fitch_dir / "infile");
    fs::copy_file(temp.path / "core-nj.nwk", fitch_dir / "intree");
    run_process({(phylip_exe / "fitch").string()}, fitch_dir, "U\nY\n", fitch_dir / "run.log");
    const auto core_fitted = temp.path / "core-fitch.nwk";
    run_process({core.string(), "fit", (temp.path / "core-nj.nwk").string(),
                 "--distances", core_matrix.string(), "--objective", "fitch-margoliash",
                 "--power", "2", "--nonnegative", "--output", core_fitted.string()},
                temp.path, "", temp.path / "core-fitch.log");
    compare_trees(fitch_dir / "outtree", core_fitted, "FITCH", 1e-4);
    const double upstream_ssq = parse_number_after(fitch_dir / "outfile", "Sum of squares =");
    const double core_ssq = parse_number_after(temp.path / "core-fitch.log", "sum_squares=");
    const double ssq_delta = std::abs(upstream_ssq - 2.0 * core_ssq);
    if (ssq_delta > 1e-4) {
      throw std::runtime_error("FITCH: normalized sum-of-squares difference " +
                               std::to_string(ssq_delta) + " exceeds tolerance");
    }
    std::cout << "FITCH: normalized_ssq_delta=" << ssq_delta << '\n';

    // Both programs search topologies: fitch by itself, PHYLOCORE by NNI from UPGMA.
    for (const unsigned seed : {1U, 2U, 3U}) {
      const std::string name = "search-" + std::to_string(seed);
      const auto dir = temp.path / name;
      fs::create_directories(dir);
      write_text(dir / "input.fasta", random_alignment(12, 400, seed));
      run_process({core.string(), "distance", "input.fasta", "--model", "jc69", "--output",
                   "infile"}, dir, "", dir / "distance.log");
      run_process({core.string(), "build", "infile", "--method", "upgma", "--output",
                   "upgma.nwk"}, dir, "", dir / "build.log");
      run_process({core.string(), "fit", "upgma.nwk", "--distances", "infile", "--search",
                   "nni", "--output", "searched.nwk"}, dir, "", dir / "search.log");
      run_process({(phylip_exe / "fitch").string()}, dir, "Y\n", dir / "fitch.log");
      const double reference = parse_number_after(dir / "outfile", "Sum of squares =");
      const double found = 2.0 * parse_number_after(dir / "search.log", " sum_squares=");
      if (found > reference + 1e-4) {
        throw std::runtime_error(name + ": NNI search ends at " + std::to_string(found) +
                                 ", fitch at " + std::to_string(reference));
      }
      std::cout << name << ": ssq=" << found << " fitch=" << reference << '\n';
    }

    std::cout << "PHYLIP differential checks passed\n";
    return 0;
  } catch (const std::exception& error) {
    std::cerr << "error: " << error.what() << '\n';
    return 1;
  }
}
