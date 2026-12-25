#include "phylocore/io.hpp"

#include <algorithm>
#include <cctype>
#include <charconv>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <optional>
#include <set>
#include <sstream>

namespace phylocore {
namespace {

std::string trim(std::string value) {
  auto is_space = [](unsigned char ch) { return std::isspace(ch) != 0; };
  while (!value.empty() && is_space(static_cast<unsigned char>(value.back()))) value.pop_back();
  auto first = std::find_if_not(value.begin(), value.end(), is_space);
  if (first == value.end()) return {};
  value.erase(value.begin(), first);
  return value;
}

std::string strip_whitespace(std::string value) {
  value.erase(std::remove_if(value.begin(), value.end(), [](unsigned char ch) {
    return std::isspace(ch) != 0;
  }), value.end());
  return value;
}

std::ifstream open_input(const std::filesystem::path& path) {
  std::ifstream input(path);
  if (!input) throw Error("cannot open input file: " + path.string());
  return input;
}

std::ofstream open_output(const std::filesystem::path& path) {
  std::ofstream output(path);
  if (!output) throw Error("cannot open output file: " + path.string());
  return output;
}

// Unlike stream extraction, this does not wrap negative numbers around.
bool parse_count(const std::string& text, std::size_t& value) {
  const auto result = std::from_chars(text.data(), text.data() + text.size(), value);
  return result.ec == std::errc{} && result.ptr == text.data() + text.size();
}

std::pair<std::size_t, std::size_t> parse_dimensions(const std::string& line) {
  std::istringstream stream(line);
  std::string taxa;
  std::string sites;
  std::pair<std::size_t, std::size_t> result;
  if (!(stream >> taxa >> sites) || !parse_count(taxa, result.first) ||
      !parse_count(sites, result.second) || result.first == 0) {
    throw Error("invalid PHYLIP dimensions");
  }
  return result;
}

// Splits a PHYLIP record into label and sequence. Without whitespace the label is
// the classic ten-character field.
std::pair<std::string, std::string> split_phylip_record(const std::string& line) {
  auto label_end = line.find_first_of(" \t");
  if (label_end == std::string::npos) label_end = std::min<std::size_t>(10, line.size());
  return {trim(line.substr(0, label_end)), strip_whitespace(line.substr(label_end))};
}

// Reads one matrix entry; "nan" marks a missing distance.
double read_distance_value(std::istream& input) {
  std::string token;
  if (!(input >> token)) throw Error("incomplete distance matrix");
  const char* begin = token.data() + (token.front() == '+' ? 1 : 0);
  const char* end = token.data() + token.size();
  double value = 0.0;
  const auto result = std::from_chars(begin, end, value);
  if (result.ec != std::errc{} || result.ptr != end) {
    throw Error("invalid distance value: " + token);
  }
  return value;
}

std::string quote_newick(const std::string& label) {
  if (label.find_first_of(" \t\r\n()[],:;'") == std::string::npos) return label;
  std::string quoted = "'";
  for (char ch : label) {
    quoted.push_back(ch);
    if (ch == '\'') quoted.push_back('\'');
  }
  quoted.push_back('\'');
  return quoted;
}

class NewickParser {
 public:
  explicit NewickParser(std::string text) : text_(std::move(text)) {}

  Tree parse() {
    Tree tree;
    tree_ = &tree;
    skip_space();
    const int root = parse_subtree();
    tree.root = root;
    if (consume(':')) (void)parse_length();
    if (!consume(';')) throw Error("Newick tree is missing a terminating semicolon");
    skip_space();
    if (pos_ != text_.size()) throw Error("unexpected text after Newick tree");
    tree.validate();
    return tree;
  }

 private:
  std::string text_;
  std::size_t pos_ = 0;
  Tree* tree_ = nullptr;

  void skip_space() {
    while (pos_ < text_.size() && std::isspace(static_cast<unsigned char>(text_[pos_]))) ++pos_;
  }

  bool consume(char ch) {
    skip_space();
    if (pos_ < text_.size() && text_[pos_] == ch) {
      ++pos_;
      return true;
    }
    return false;
  }

  void skip_comment() {
    if (pos_ >= text_.size() || text_[pos_] != '[') return;
    int depth = 0;
    do {
      if (text_[pos_] == '[') ++depth;
      if (text_[pos_] == ']') --depth;
      ++pos_;
    } while (pos_ < text_.size() && depth > 0);
    if (depth != 0) throw Error("unterminated Newick comment");
  }

  std::string parse_label() {
    skip_space();
    std::string label;
    if (pos_ < text_.size() && text_[pos_] == '\'') {
      ++pos_;
      bool closed = false;
      while (pos_ < text_.size()) {
        char ch = text_[pos_++];
        if (ch == '\'') {
          if (pos_ < text_.size() && text_[pos_] == '\'') {
            label.push_back('\'');
            ++pos_;
          } else {
            closed = true;
            break;
          }
        } else {
          label.push_back(ch);
        }
      }
      if (!closed) throw Error("unterminated quoted Newick label");
    } else {
      while (pos_ < text_.size()) {
        const char ch = text_[pos_];
        if (std::isspace(static_cast<unsigned char>(ch)) || ch == '(' || ch == ')' ||
            ch == ',' || ch == ':' || ch == ';' || ch == '[' || ch == ']') break;
        label.push_back(ch);
        ++pos_;
      }
    }
    skip_comment();
    return label;
  }

  double parse_length() {
    skip_space();
    const auto begin = pos_;
    while (pos_ < text_.size()) {
      const char ch = text_[pos_];
      if (std::isdigit(static_cast<unsigned char>(ch)) || ch == '.' || ch == '-' || ch == '+' ||
          ch == 'e' || ch == 'E') {
        ++pos_;
      } else {
        break;
      }
    }
    if (begin == pos_) throw Error("missing Newick branch length");
    const std::string token = text_.substr(begin, pos_ - begin);
    double value = 0.0;
    const auto result = std::from_chars(token.data(), token.data() + token.size(), value);
    if (result.ec != std::errc{} || result.ptr != token.data() + token.size()) {
      throw Error("invalid Newick branch length: " + token);
    }
    return value;
  }

  int parse_subtree() {
    skip_space();
    int node = -1;
    if (consume('(')) {
      node = tree_->add_internal_node();
      if (consume(')')) throw Error("empty Newick subtree");
      for (;;) {
        const int child = parse_subtree();
        double length = 0.0;
        if (consume(':')) length = parse_length();
        tree_->add_edge(node, child, length);
        if (consume(',')) continue;
        if (consume(')')) break;
        throw Error("expected ',' or ')' in Newick tree");
      }
      const std::string internal_label = parse_label();
      (void)internal_label;
    } else {
      const std::string label = parse_label();
      if (label.empty()) throw Error("empty Newick leaf label");
      node = tree_->add_taxon(label);
    }
    return node;
  }
};

void write_subtree(std::ostream& output, const Tree& tree, int node, int parent) {
  if (tree.is_taxon(node)) {
    output << quote_newick(tree.taxon_labels.at(tree.taxon_id(node)).value());
  } else {
    output << '(';
    bool first = true;
    for (const auto& [child, edge_id] : tree.adjacency.at(node)) {
      if (child == parent) continue;
      if (!first) output << ',';
      first = false;
      write_subtree(output, tree, child, node);
      if (parent != -1 || tree.adjacency.at(node).size() > 1) {
        output << ':' << std::fixed << std::setprecision(10) << tree.edges.at(edge_id).length;
      }
    }
    output << ')';
  }
}

}  // namespace

Alignment read_alignment(const std::filesystem::path& path, const std::string& alphabet) {
  auto input = open_input(path);
  std::vector<std::string> lines;
  std::string line;
  while (std::getline(input, line)) {
    if (!line.empty() && line.back() == '\r') line.pop_back();
    if (!trim(line).empty()) lines.push_back(line);
  }
  if (lines.empty()) throw Error("alignment file is empty");

  Alignment alignment;
  alignment.alphabet = alphabet;
  std::size_t cursor = 0;
  if (lines.front().starts_with('>')) {
    std::string label;
    std::string sequence;
    auto finish_record = [&]() {
      if (label.empty()) return;
      alignment.taxa.add(label);
      alignment.sequences.push_back(strip_whitespace(sequence));
    };
    while (cursor < lines.size()) {
      line = lines[cursor++];
      if (line.starts_with('>')) {
        finish_record();
        std::istringstream header(line.substr(1));
        header >> label;
        sequence.clear();
        if (label.empty()) throw Error("empty FASTA header");
      } else {
        if (label.empty()) throw Error("FASTA sequence before first header");
        sequence += line;
      }
    }
    finish_record();
  } else {
    const auto [taxa, sites] = parse_dimensions(lines[cursor++]);
    if (taxa > lines.size()) throw Error("PHYLIP file has fewer sequences than declared");
    std::vector<std::string> sequences(taxa);
    std::vector<bool> started(taxa, false);
    // Continuation lines extend the current record until every taxon has started.
    // After that they either finish the last record (sequential layout) or cycle
    // through the taxa block by block (interleaved layout).
    std::optional<bool> interleaved;
    std::size_t next_interleaved = 0;
    while (cursor < lines.size()) {
      line = lines[cursor++];
      const std::size_t started_count = alignment.taxa.size();
      bool is_continuation = std::isspace(static_cast<unsigned char>(line.front())) != 0;
      if (!is_continuation && started_count == taxa) {
        // Later interleaved blocks may start in the first column without a label.
        const bool labeled =
            alignment.taxa.find(split_phylip_record(line).first).has_value();
        const bool incomplete = std::any_of(
            sequences.begin(), sequences.end(),
            [&](const std::string& value) { return value.size() < sites; });
        is_continuation = !labeled && incomplete;
      }
      if (is_continuation) {
        if (started_count == 0) throw Error("PHYLIP continuation line before first sequence");
        std::size_t target = started_count - 1;
        if (started_count == taxa) {
          if (!interleaved) {
            interleaved = std::any_of(sequences.begin(), sequences.end() - 1,
                                      [&](const std::string& value) {
                                        return value.size() < sites;
                                      });
          }
          if (*interleaved) {
            target = next_interleaved;
            next_interleaved = (next_interleaved + 1) % taxa;
          }
        }
        sequences[target] += strip_whitespace(line);
        if (sequences[target].size() > sites) {
          throw Error("PHYLIP sequence exceeds declared length");
        }
        continue;
      }
      const auto [label, sequence] = split_phylip_record(line);
      if (label.empty()) throw Error("empty PHYLIP taxon label");
      const auto existing = alignment.taxa.find(label);
      if (existing) {
        sequences[*existing] += sequence;
      } else {
        if (alignment.taxa.size() >= taxa) throw Error("too many PHYLIP sequences");
        alignment.taxa.add(label);
        const auto id = alignment.taxa.size() - 1;
        sequences[id] = sequence;
        started[id] = true;
      }
      if (sequence.size() > sites) throw Error("PHYLIP sequence exceeds declared length");
    }
    for (std::size_t i = 0; i < taxa; ++i) {
      if (!started[i] || sequences[i].size() != sites) {
        throw Error("PHYLIP sequence length does not match declared dimensions");
      }
      alignment.sequences.push_back(std::move(sequences[i]));
    }
  }
  alignment.site_weights.assign(alignment.length(), 1.0);
  alignment.partitions.assign(alignment.length(), {});
  alignment.validate();
  return alignment;
}

void write_alignment(const Alignment& alignment, const std::filesystem::path& path) {
  alignment.validate();
  auto output = open_output(path);
  for (std::size_t i = 0; i < alignment.taxa.size(); ++i) {
    output << '>' << alignment.taxa.label(i) << '\n' << alignment.sequences[i] << '\n';
  }
}

std::pair<DistanceMatrix, std::vector<std::string>> read_labeled_distance_matrix(
    const std::filesystem::path& path) {
  auto input = open_input(path);
  std::string dimension;
  std::size_t n = 0;
  if (!(input >> dimension) || !parse_count(dimension, n) || n == 0) {
    throw Error("invalid distance matrix dimension");
  }
  DistanceMatrix matrix;  // allocated once a complete first row confirms n
  std::vector<double> row;
  std::vector<std::string> labels;
  std::set<std::string> seen_labels;
  std::string label;
  for (std::size_t i = 0; i < n; ++i) {
    if (!(input >> label)) throw Error("missing distance matrix label");
    if (!seen_labels.insert(label).second) {
      throw Error("duplicate distance matrix label: " + label);
    }
    labels.push_back(label);
    row.clear();
    for (std::size_t j = 0; j < n; ++j) row.push_back(read_distance_value(input));
    if (i == 0) matrix = DistanceMatrix(n);
    for (std::size_t j = 0; j < n; ++j) {
      const double value = row[j];
      // Same absolute tolerance as PHYLIP 3.697.
      if (j < i && !(std::isnan(value) && std::isnan(matrix(i, j))) &&
          !(std::abs(value - matrix(i, j)) <= 1e-9)) {
        throw Error("distance matrix is not symmetric: " + labels[i] + " and " + labels[j]);
      }
      matrix(i, j) = value;
    }
  }
  std::string extra;
  if (input >> extra) throw Error("unexpected data after distance matrix");
  matrix.validate();
  return {std::move(matrix), std::move(labels)};
}

DistanceMatrix read_distance_matrix(const std::filesystem::path& path) {
  return read_labeled_distance_matrix(path).first;
}

void write_distance_matrix(const DistanceMatrix& matrix,
                           const std::vector<std::string>& labels,
                           const std::filesystem::path& path) {
  matrix.validate();
  if (labels.size() != matrix.size()) throw Error("distance label count mismatch");
  auto output = open_output(path);
  output << std::setprecision(10) << matrix.size() << '\n';
  for (std::size_t i = 0; i < matrix.size(); ++i) {
    if (labels[i].empty() || labels[i].find_first_of(" \t\r\n") != std::string::npos) {
      throw Error("PHYLIP distance output requires nonempty labels without whitespace");
    }
    if (labels[i].size() < 10) {
      output << std::left << std::setw(10) << labels[i] << std::right;
    } else {
      output << labels[i] << '\t';
    }
    for (std::size_t j = 0; j < matrix.size(); ++j) output << ' ' << matrix(i, j);
    output << '\n';
  }
}

Tree read_newick(const std::filesystem::path& path) {
  auto input = open_input(path);
  std::ostringstream buffer;
  buffer << input.rdbuf();
  return NewickParser(buffer.str()).parse();
}

std::vector<Tree> read_newick_ensemble(const std::filesystem::path& path) {
  auto input = open_input(path);
  std::ostringstream buffer;
  buffer << input.rdbuf();
  const std::string text = buffer.str();
  std::vector<Tree> trees;
  std::size_t begin = 0;
  bool quoted = false;
  int comment_depth = 0;
  for (std::size_t i = 0; i < text.size(); ++i) {
    const char ch = text[i];
    if (quoted) {
      if (ch == '\'') {
        if (i + 1 < text.size() && text[i + 1] == '\'') ++i;
        else quoted = false;
      }
      continue;
    }
    if (comment_depth > 0) {
      if (ch == '[') ++comment_depth;
      if (ch == ']') --comment_depth;
      continue;
    }
    if (ch == '\'') quoted = true;
    else if (ch == '[') comment_depth = 1;
    else if (ch == ';') {
      const std::string part = text.substr(begin, i - begin + 1);
      if (part.find_first_not_of(" \t\r\n") != std::string::npos) {
        trees.push_back(NewickParser(part).parse());
      }
      begin = i + 1;
    }
  }
  if (quoted || comment_depth != 0) throw Error("unterminated Newick input");
  const std::string tail = text.substr(begin);
  if (tail.find_first_not_of(" \t\r\n") != std::string::npos) {
    throw Error("Newick tree is missing a terminating semicolon");
  }
  if (trees.empty()) throw Error("no Newick trees found");
  return trees;
}

void write_newick(const Tree& tree, const std::filesystem::path& path) {
  tree.validate();
  auto output = open_output(path);
  output << to_newick(tree);
}

std::string to_newick(const Tree& tree) {
  tree.validate();
  std::ostringstream output;
  write_subtree(output, tree, tree.root, -1);
  output << ";\n";
  return output.str();
}

}  // namespace phylocore
