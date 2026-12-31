#pragma once

#include "solver.hpp"

#if defined(__unix__) || defined(__APPLE__)
#include <cerrno>
#include <unistd.h>
#endif

namespace rlife::llsss {

inline constexpr std::array<std::uint8_t, 16> checkpoint_magic_ = {
    'R', 'L', 'I', 'F', 'E', '-', 'L', 'L', 'S', 'S', 'S', '-', 'C', 'P', 0, 1,
};
inline constexpr std::uint32_t checkpoint_version_ = 7;
inline constexpr std::uint32_t adaptive_checkpoint_version_ = 8;
inline constexpr std::uint32_t frontier_checkpoint_version_ = 9;
inline constexpr std::uint32_t frontier_zstd_encoding_ = 0x46524e59U;
inline constexpr std::uint32_t oldest_checkpoint_version_ = 4;
inline constexpr std::size_t checkpoint_buffer_size_ = 8U * 1024U * 1024U;
inline constexpr std::size_t compact_buffer_size_ = 64U * 1024U;

class CheckpointWriter {
public:
  explicit CheckpointWriter(std::ostream& output, std::size_t buffer = checkpoint_buffer_size_)
      : output_(output), encoded_(std::max(buffer, sizeof(std::uint64_t))) {}

  void bytes(const void* data, std::size_t size) {
    output_.write(static_cast<const char*>(data), static_cast<std::streamsize>(size));
    if(!output_)
      throw std::runtime_error("failed while writing checkpoint");
    checksum(data, size);
  }

  void u8(std::uint8_t value) { bytes(&value, sizeof(value)); }
  void boolean(bool value) { u8(value ? 1U : 0U); }
  void u32(std::uint32_t value) { integer(value); }
  void u64(std::uint64_t value) { integer(value); }

  void string(const std::string& value) {
    u64(value.size());
    bytes(value.data(), value.size());
  }

  void vector_u64(const std::vector<std::uint64_t>& values) {
    u64(values.size());
    for(std::size_t offset = 0; offset < values.size();) {
      const auto count = std::min(encoded_.size() / sizeof(std::uint64_t), values.size() - offset);
      for(std::size_t index = 0; index < count; ++index) {
        const auto value = values[offset + index];
        for(std::size_t byte = 0; byte < sizeof(value); ++byte)
          encoded_[index * sizeof(value) + byte] = static_cast<std::uint8_t>(value >> (8U * byte));
      }
      bytes(encoded_.data(), count * sizeof(std::uint64_t));
      offset += count;
    }
  }

  void vector_u8(const std::vector<std::uint8_t>& values) {
    u64(values.size());
    if(!values.empty())
      bytes(values.data(), values.size());
  }

  void finish() {
    const auto checksum_value = checksum_;
    std::array<std::uint8_t, sizeof(checksum_value)> encoded{};
    encode(checksum_value, encoded.data());
    output_.write(reinterpret_cast<const char*>(encoded.data()), static_cast<std::streamsize>(encoded.size()));
    if(!output_)
      throw std::runtime_error("failed while finishing checkpoint");
  }

private:
  template <class Integer> static void encode(Integer value, std::uint8_t* output) noexcept {
    for(std::size_t byte = 0; byte < sizeof(value); ++byte)
      output[byte] = static_cast<std::uint8_t>(value >> (8U * byte));
  }

  template <class Integer> void integer(Integer value) {
    std::array<std::uint8_t, sizeof(value)> encoded{};
    encode(value, encoded.data());
    bytes(encoded.data(), encoded.size());
  }

  void checksum(const void* data, std::size_t size) noexcept {
    const auto* input = static_cast<const std::uint8_t*>(data);
    for(std::size_t i = 0; i < size; ++i)
      checksum_ = (checksum_ ^ input[i]) * 1099511628211ULL;
  }

  std::ostream& output_;
  std::vector<std::uint8_t> encoded_;
  std::uint64_t checksum_ = 14695981039346656037ULL;
};

class CheckpointReader {
public:
  CheckpointReader(std::istream& input, std::uint64_t size) : input_(input), remaining_(size), encoded_(checkpoint_buffer_size_) {}

  void capture(CheckpointWriter* writer) { copy_ = writer; }

  void bytes(void* data, std::size_t size) {
    if(size > remaining_)
      throw std::runtime_error("checkpoint is truncated");
    input_.read(static_cast<char*>(data), static_cast<std::streamsize>(size));
    if(!input_)
      throw std::runtime_error("failed while reading checkpoint");
    if(copy_)
      copy_->bytes(data, size);
    checksum(data, size);
    remaining_ -= size;
  }

  [[nodiscard]] std::uint8_t u8() {
    std::uint8_t value = 0;
    bytes(&value, sizeof(value));
    return value;
  }

  [[nodiscard]] bool boolean() {
    const auto value = u8();
    if(value > 1U)
      throw std::runtime_error("invalid boolean in checkpoint");
    return value != 0;
  }

  [[nodiscard]] std::uint32_t u32() { return integer<std::uint32_t>(); }
  [[nodiscard]] std::uint64_t u64() { return integer<std::uint64_t>(); }

  [[nodiscard]] std::string string() {
    const auto size = u64();
    if(size > remaining_ || size > std::numeric_limits<std::size_t>::max())
      throw std::runtime_error("invalid string size in checkpoint");
    std::string value(static_cast<std::size_t>(size), '\0');
    bytes(value.data(), value.size());
    return value;
  }

  [[nodiscard]] std::vector<std::uint64_t> vector_u64() {
    const auto count = u64();
    if(count > std::numeric_limits<std::size_t>::max() || count > remaining_ / sizeof(std::uint64_t))
      throw std::runtime_error("invalid vector size in checkpoint");
    std::vector<std::uint64_t> values(static_cast<std::size_t>(count));
    for(std::size_t offset = 0; offset < values.size();) {
      const auto chunk = std::min(encoded_.size() / sizeof(std::uint64_t), values.size() - offset);
      bytes(encoded_.data(), chunk * sizeof(std::uint64_t));
      for(std::size_t index = 0; index < chunk; ++index)
        values[offset + index] = decode<std::uint64_t>(encoded_.data() + index * sizeof(std::uint64_t));
      offset += chunk;
    }
    return values;
  }

  [[nodiscard]] std::vector<std::uint8_t> vector_u8() {
    const auto count = u64();
    if(count > remaining_ || count > std::numeric_limits<std::size_t>::max())
      throw std::runtime_error("invalid byte-vector size in checkpoint");
    std::vector<std::uint8_t> values(static_cast<std::size_t>(count));
    if(!values.empty())
      bytes(values.data(), values.size());
    return values;
  }

  [[nodiscard]] std::uint64_t finish() {
    if(remaining_ != sizeof(std::uint64_t))
      throw std::runtime_error("checkpoint has trailing or missing data");
    std::array<std::uint8_t, sizeof(std::uint64_t)> encoded{};
    input_.read(reinterpret_cast<char*>(encoded.data()), static_cast<std::streamsize>(encoded.size()));
    if(!input_)
      throw std::runtime_error("checkpoint checksum is truncated");
    remaining_ = 0;
    if(decode<std::uint64_t>(encoded.data()) != checksum_)
      throw std::runtime_error("checkpoint checksum mismatch");
    return checksum_;
  }

private:
  template <class Integer> static Integer decode(const std::uint8_t* input) noexcept {
    Integer value = 0;
    for(std::size_t byte = 0; byte < sizeof(value); ++byte)
      value |= static_cast<Integer>(input[byte]) << (8U * byte);
    return value;
  }

  template <class Integer> Integer integer() {
    std::array<std::uint8_t, sizeof(Integer)> encoded{};
    bytes(encoded.data(), encoded.size());
    return decode<Integer>(encoded.data());
  }

  void checksum(const void* data, std::size_t size) noexcept {
    const auto* input = static_cast<const std::uint8_t*>(data);
    for(std::size_t i = 0; i < size; ++i)
      checksum_ = (checksum_ ^ input[i]) * 1099511628211ULL;
  }

  std::istream& input_;
  CheckpointWriter* copy_ = nullptr;
  std::uint64_t remaining_;
  std::vector<std::uint8_t> encoded_;
  std::uint64_t checksum_ = 14695981039346656037ULL;
};

inline void checkpoint_interrupt_handler_(int) {
  checkpoint_interrupt_flag.test_and_set(std::memory_order_relaxed);
#if defined(__unix__) || defined(__APPLE__)
  // A worker may already hold a stream lock when it receives SIGINT.
  const auto saved_errno = errno;
  constexpr char message[] = "Interrupt requested. Will exit at the next safe point.\n";
  const auto written = ::write(STDERR_FILENO, message, sizeof(message) - 1);
  (void)written;
  errno = saved_errno;
#endif
}

inline void configure_checkpoint_interrupt(bool enabled) {
  checkpoint_interrupt_flag.clear(std::memory_order_relaxed);
  if(std::signal(SIGINT, enabled ? checkpoint_interrupt_handler_ : SIG_DFL) == SIG_ERR)
    throw std::runtime_error("cannot configure Ctrl-C handling");
}

inline void Solver::write_config(CheckpointWriter& output, const Options& options) {
  output.string(options.rule);
  output.string(options.geometry);
  output.string(options.start);
  // The high bit marks --gutter. Upstream rlife rejects such a file
  // instead of resuming it as an ordinary odd search.
  output.u8(static_cast<std::uint8_t>(options.left_edge) | (options.gutter ? 0x80U : 0U));
  output.u8(static_cast<std::uint8_t>(options.right_edge));
  output.boolean(options.bcaf);
  output.boolean(options.detect_ends);
  output.boolean(options.halt_on_ends);
  output.boolean(options.phase_progress);
  output.u64(static_cast<std::uint64_t>(options.worker_count));
  output.u64(options.halt_height < 0 ? 0U : static_cast<std::uint64_t>(options.halt_height) + 1U);
  output.u8(static_cast<std::uint8_t>(options.partial_mode));
  output.u64(static_cast<std::uint64_t>(options.partial_every));
  output.string(options.partial_output);
  output.string(options.stats_output);
  output.boolean(options.verbose);
  output.boolean(options.phase_timings);
  output.u8(static_cast<std::uint8_t>(options.save_mode));
  output.u64(static_cast<std::uint64_t>(options.save_every));
  output.string(options.savedir);
  output.string(options.search_name);
  output.u64(options.max_rss_bytes);
}

inline int Solver::checkpoint_positive_int(CheckpointReader& input, std::string_view field) {
  const auto value = input.u64();
  if(value == 0 || value > static_cast<std::uint64_t>(std::numeric_limits<int>::max())) {
    throw std::runtime_error("invalid " + std::string(field) + " in checkpoint");
  }
  return static_cast<int>(value);
}

inline Options Solver::read_config(CheckpointReader& input, std::uint32_t checkpoint_version) {
  Options options;
  options.rule = input.string();
  options.geometry = input.string();
  options.start = input.string();
  const auto stored_edge = input.u8();
  options.gutter = stored_edge & 0x80U;
  const std::uint8_t left_edge = stored_edge & 0x7fU;
  const auto right_edge = input.u8();
  if(left_edge > static_cast<std::uint8_t>(EdgeMode::GlideOdd) || right_edge > static_cast<std::uint8_t>(EdgeMode::GlideOdd)) {
    throw std::runtime_error("invalid edge mode in checkpoint");
  }
  options.left_edge = static_cast<EdgeMode>(left_edge);
  options.right_edge = static_cast<EdgeMode>(right_edge);
  options.bcaf = input.boolean();
  options.detect_ends = input.boolean();
  options.halt_on_ends = input.boolean();
  options.phase_progress = input.boolean();
  options.worker_count = checkpoint_positive_int(input, "thread count");
  const auto encoded_halt = input.u64();
  if(encoded_halt > static_cast<std::uint64_t>(std::numeric_limits<int>::max()) + 1U) {
    throw std::runtime_error("invalid halt in checkpoint");
  }
  options.halt_height = encoded_halt == 0 ? -1 : static_cast<int>(encoded_halt - 1U);
  const auto partial_mode = input.u8();
  if(partial_mode > static_cast<std::uint8_t>(PartialMode::Record)) {
    throw std::runtime_error("invalid partial mode in checkpoint");
  }
  options.partial_mode = static_cast<PartialMode>(partial_mode);
  options.partial_every = checkpoint_positive_int(input, "partial interval");
  options.partial_output = input.string();
  options.stats_output = input.string();
  options.verbose = input.boolean();
  options.verbose = false; // not to be persisted in checkpoints
  options.phase_timings = input.boolean();
  const auto save_mode = input.u8();
  if(save_mode > static_cast<std::uint8_t>(SaveMode::Pause)) {
    throw std::runtime_error("invalid save mode in checkpoint");
  }
  options.save_mode = static_cast<SaveMode>(save_mode);
  options.save_every = checkpoint_positive_int(input, "save interval");
  const auto stored_save_path = input.string();
  if(checkpoint_version >= 6U) {
    options.savedir = stored_save_path;
  } else if(stored_save_path == "save") {
    options.savedir = "saves";
  } else {
    const std::filesystem::path legacy_savefile(stored_save_path);
    std::error_code error;
    const bool was_directory = std::filesystem::is_directory(legacy_savefile, error) || stored_save_path.ends_with('/') || stored_save_path.ends_with('\\');
    options.savedir = was_directory ? stored_save_path : legacy_savefile.parent_path().string();
    if(options.savedir.empty())
      options.savedir = ".";
  }
  options.search_name = checkpoint_version >= 5U ? input.string() : "save";
  options.max_rss_bytes = checkpoint_version >= 7U ? input.u64() : 0U;
  if(options.rule.empty() || options.geometry.empty() || options.start.empty() || options.savedir.empty()) {
    throw std::runtime_error("checkpoint configuration has an empty required value");
  }
  if(!valid_search_name(options.search_name))
    throw std::runtime_error("checkpoint configuration has an invalid search name");
  return options;
}

template <class T> inline void Solver::merge_immutable(const Options& command_line, const Options& saved, std::string_view name, T Options::* member) {
  if(command_line.explicitly_set.contains(std::string(name)) && command_line.*member != saved.*member) {
    throw std::runtime_error("cannot alter checkpoint search-tree option " + std::string(name));
  }
  options_.*member = saved.*member;
}

template <class T> inline void Solver::merge_mutable(const Options& command_line, const Options& saved, std::string_view name, T Options::* member) {
  if(!command_line.explicitly_set.contains(std::string(name))) {
    options_.*member = saved.*member;
  }
}

inline void Solver::merge_checkpoint_config(const Options& saved) {
  const auto command_line = options_;
  merge_immutable(command_line, saved, "rule", &Options::rule);
  merge_immutable(command_line, saved, "geometry", &Options::geometry);
  merge_immutable(command_line, saved, "start", &Options::start);
  merge_immutable(command_line, saved, "left_edge", &Options::left_edge);
  merge_immutable(command_line, saved, "right_edge", &Options::right_edge);
  merge_immutable(command_line, saved, "gutter", &Options::gutter);
  merge_immutable(command_line, saved, "bcaf", &Options::bcaf);

  merge_mutable(command_line, saved, "detect_ends", &Options::detect_ends);
  merge_mutable(command_line, saved, "halt_on_ends", &Options::halt_on_ends);
  merge_mutable(command_line, saved, "phase_progress", &Options::phase_progress);
  merge_mutable(command_line, saved, "threads", &Options::worker_count);
  merge_mutable(command_line, saved, "halt_height", &Options::halt_height);
  merge_mutable(command_line, saved, "max_rss", &Options::max_rss_bytes);
  if(!command_line.explicitly_set.contains("partials")) {
    options_.partial_mode = saved.partial_mode;
    options_.partial_every = saved.partial_every;
  }
  merge_mutable(command_line, saved, "partial_output", &Options::partial_output);
  merge_mutable(command_line, saved, "stats_output", &Options::stats_output);
  merge_mutable(command_line, saved, "verbose", &Options::verbose);
  merge_mutable(command_line, saved, "phase_timings", &Options::phase_timings);
  if(!command_line.explicitly_set.contains("save")) {
    options_.save_mode = saved.save_mode;
    options_.save_every = saved.save_every;
  }
  merge_mutable(command_line, saved, "savedir", &Options::savedir);
  merge_mutable(command_line, saved, "search_name", &Options::search_name);
}

inline std::size_t Solver::checkpoint_size(std::uint64_t value, std::string_view field) {
  if(value > std::numeric_limits<std::size_t>::max()) {
    throw std::runtime_error("checkpoint " + std::string(field) + " does not fit this platform");
  }
  return static_cast<std::size_t>(value);
}

inline void Solver::load_checkpoint(const std::string& path, FrontierImage* image) {
  const bool reuse = image && !image->metadata.empty();
  std::vector<char> stream_buffer;
  std::ifstream file;
  std::istringstream memory;
  if(reuse) {
    memory.str(image->metadata);
    memory.seekg(0, std::ios::end);
  } else {
    stream_buffer.resize(checkpoint_buffer_size_);
    file.rdbuf()->pubsetbuf(stream_buffer.data(), static_cast<std::streamsize>(stream_buffer.size()));
    file.open(path, std::ios::binary | std::ios::ate);
  }
  std::istream& input = reuse ? static_cast<std::istream&>(memory) : file;
  if(!input) {
    throw std::runtime_error("cannot open checkpoint: " + path);
  }
  const auto end = input.tellg();
  if(end < 0) {
    throw std::runtime_error("cannot determine checkpoint size: " + path);
  }
  input.seekg(0);
  CheckpointReader reader(input, static_cast<std::uint64_t>(end));
  std::array<std::uint8_t, checkpoint_magic_.size()> magic{};
  reader.bytes(magic.data(), magic.size());
  const auto checkpoint_version = reader.u32();
  if(magic != checkpoint_magic_ || checkpoint_version < oldest_checkpoint_version_ || checkpoint_version > frontier_checkpoint_version_) {
    throw std::runtime_error("unsupported checkpoint format: " + path);
  }

  // Retain the exact config and graph, before inspection-only overrides.
  // Replaying these bytes through the normal reader keeps child overrides
  // and all configuration validation identical to a direct load.
  std::ostringstream metadata;
  std::optional<CheckpointWriter> capture;
  if(image && !reuse && checkpoint_version == frontier_checkpoint_version_) {
    // Metadata is mirrored directly by bytes(). No large vector needs
    // re-encoding while the full parent checkpoint is also resident.
    capture.emplace(metadata, compact_buffer_size_);
    capture->bytes(magic.data(), magic.size());
    capture->u32(checkpoint_version);
    reader.capture(&*capture);
  }
  const auto saved = read_config(reader, checkpoint_version);
  merge_checkpoint_config(saved);
  bool stored_compressed = false;
  if(checkpoint_version >= adaptive_checkpoint_version_) {
    // Pin the chosen engine. A new auto-selection policy must never
    // reinterpret a row queue as a slice frontier (or vice versa).
    if(options_.explicitly_set.contains("boundary_rows") || options_.boundary_gap || options_.rolling_cover ||
       options_.return_strip || options_.terminal_rows || !options_.bcaf || !options_.detect_ends ||
       !options_.halt_on_ends || options_.halt_height >= 0 ||
       (options_.partial_mode != PartialMode::None && options_.partial_mode != PartialMode::Record))
      throw std::runtime_error("cannot change adaptive search constraints on resume");
    options_.return_plan = reader.boolean() ? ReturnPlan::Rows : ReturnPlan::Slices;
    if(checkpoint_version == frontier_checkpoint_version_) {
      if(options_.return_plan != ReturnPlan::Rows)
        throw std::runtime_error("invalid frontier checkpoint");
      options_.return_plan = ReturnPlan::Frontier;
      auto read_option = [&](const char* name, unsigned& option) {
        const auto stored = reader.u32();
        if(!options_.explicitly_set.contains(name))
          option = stored;
      };
      auto& f = options_.frontier;
      read_option("--frontier-step", f.step);
      read_option("--frontier-lookahead", f.lookahead);
      read_option("--frontier-target", f.target);
      read_option("--frontier-cache", f.cache);
      const auto mode = reader.u32();
      if(mode > static_cast<unsigned>(FrontierOrder::Cycle))
        throw std::runtime_error("invalid frontier ordering in checkpoint");
      if(!options_.explicitly_set.contains("--frontier-order"))
        f.order = static_cast<FrontierOrder>(mode);
      const auto encoding = reader.u32();
      stored_compressed = encoding == frontier_zstd_encoding_;
      if(!options_.explicitly_set.contains("--frontier-storage"))
        f.compressed = stored_compressed;
      if(stored_compressed || f.compressed)
        FrontierStorage::require_codec();
      if(encoding >= 0x46524e55U && encoding <= frontier_zstd_encoding_)
        read_option("--frontier-pairs", f.pairs);
      else if(encoding != 0x46524e54U)
        throw std::runtime_error("unsupported frontier queue encoding");
      if(encoding >= 0x46524e56U) {
        frontier_progress_.probe = reader.u32();
        if(frontier_progress_.probe > FrontierOptions::max_probe)
          throw std::runtime_error("bad saved lookahead");
      }
      if(encoding >= 0x46524e57U)
        frontier_progress_.goal = checkpoint_size(reader.u64(), "frontier goal");
    }
    options_.return_by = reader.u32();
    options_.probe_returns = reader.u32();
    if(reader.boolean())
      options_.terminal_rows = reader.u32();
    options_.boundary_rows = reader.u32();
    options_.boundary_gap = reader.u32();
    options_.rolling_cover = reader.u32();
    options_.return_strip = reader.u32();
    const auto seconds = reader.u32();
    if(!options_.explicitly_set.contains("checkpoint_seconds") && options_.save_mode == SaveMode::Pause)
      options_.checkpoint_seconds = seconds;
    if(options_.row_limit) {
      options_.save_mode = SaveMode::Pause;
      options_.checkpoint_seconds = 0;
    }
    if(options_.boundary_rows < 1 || options_.boundary_rows > 3 ||
       (options_.save_mode != SaveMode::Pause && options_.save_mode != SaveMode::None))
      throw std::runtime_error("adaptive resume supports --save pause or none");
    saved_return_cut_ = checkpoint_size(reader.u64(), "return cut");
    saved_probe_cut_ = checkpoint_size(reader.u64(), "probe cut");
    confirmed_through_ = checkpoint_size(reader.u64(), "confirmed bound");
    (void)reader.u64(); // Old depth record. Each resumed run starts its own.
    row_choices_ = reader.u64();
    row_kept_ = reader.u64();
    if(capture) {
      reader.capture(nullptr);
      capture->u64(0);
    }
    const auto jobs = reader.u64();
    if(jobs && options_.return_plan == ReturnPlan::Slices)
      throw std::runtime_error("unexpected row jobs in slice checkpoint");
    FrontierStorage codec;
    auto ingest = [&](auto& block) {
      if(options_.return_plan == ReturnPlan::Frontier && !stored_compressed) {
        if(FrontierStorage::packed(block))
          throw std::runtime_error("unexpected compressed frontier block");
        if(options_.frontier.compressed)
          codec.pack(block);
      }
    };
    if(reuse) {
      if(jobs || image->blocks.empty())
        throw std::logic_error("invalid partition snapshot");
      row_jobs_.swap(image->blocks);
      for(auto& block : row_jobs_)
        ingest(block);
    } else {
      for(std::uint64_t i = 0; i < jobs; ++i)
        ingest(row_jobs_.emplace_back(reader.vector_u64()));
    }
    if(capture)
      reader.capture(&*capture);
  }
  exhausted_ = reader.boolean();
  completion_at_current_row_ = reader.boolean();
  width_ = checkpoint_size(reader.u64(), "width");
  height_ = checkpoint_size(reader.u64(), "height");
  const auto slice_count = checkpoint_size(reader.u64(), "slice count");
  if(!reader.boolean())
    throw std::runtime_error("checkpoint uses the removed dense relation representation");
  bcaf_clause_begin_depth_ = checkpoint_size(reader.u64(), "first BCAF clause depth");
  if(width_ < 3 || (!exhausted_ && slice_count != width_ - 1U) || (exhausted_ && slice_count != 0)) {
    throw std::runtime_error("checkpoint slice count does not match its width/state");
  }
  slices_.clear();
  slices_.reserve(slice_count);
  for(std::size_t index = 0; index < slice_count; ++index) {
    const auto depth = checkpoint_size(reader.u64(), "tree depth");
    const auto nodes = reader.u64();
    auto levels = reader.vector_u64();
    auto words = reader.vector_u64();
    auto bcaf_child_clauses = reader.vector_u8();
    auto slice = SuccinctSliceTree::from_checkpoint(std::move(words), std::move(levels), nodes, depth);
    slice.restore_bcaf_clauses(bcaf_clause_begin_depth_, std::move(bcaf_child_clauses));
    slices_.push_back(std::move(slice));
  }

  pair_gates_ready_ = reader.boolean();
  pair_gate_depth_ = checkpoint_size(reader.u64(), "pair-gate depth");
  const auto gate_count = checkpoint_size(reader.u64(), "pair-gate count");
  const auto expected_gates = pair_gates_ready_ && !slices_.empty() ? slices_.size() - 1U : 0U;
  if(gate_count != expected_gates || (!exhausted_ && !pair_gates_ready_)) {
    throw std::runtime_error("checkpoint pair gates do not match its slices");
  }
  pair_gates_.clear();
  pair_gates_.reserve(gate_count);
  for(std::size_t index = 0; index < gate_count; ++index) {
    PairGate gate;
    gate.bit_count = reader.u64();
    const auto stored_bits = reader.u64();
    auto words = reader.vector_u64();
    if(stored_bits != 0 || !words.empty())
      throw std::runtime_error("checkpoint uses the removed dense pair-gate representation");
    const auto index_depth = checkpoint_size(reader.u64(), "pair-gate index depth");
    if(index_depth > std::numeric_limits<std::uint32_t>::max())
      throw std::runtime_error("checkpoint pair-gate index depth is too large");
    gate.index_depth = static_cast<std::uint32_t>(index_depth);
    gate.index_words_per_path = static_cast<std::uint32_t>((3U * static_cast<std::size_t>(gate.index_depth) + 63U) / 64U);
    gate.index_starts = reader.vector_u64();
    gate.index_paths = reader.vector_u64();
    const bool has_index = !gate.index_starts.empty() || !gate.index_paths.empty();
    if(has_index && !gate.index_ready(gate.index_depth))
      throw std::runtime_error("checkpoint pair gate has an invalid sparse index");
    pair_gates_.push_back(std::move(gate));
  }
  loaded_checkpoint_fingerprint_ = CheckpointFingerprint{static_cast<std::uint64_t>(end), reader.finish()};
  if(capture) {
    capture->finish();
    image->metadata = std::move(metadata).str();
    image->source = loaded_checkpoint_fingerprint_;
  } else if(reuse) {
    loaded_checkpoint_fingerprint_ = image->source;
  }
  // Validate the checksum before decoding any frame. Ordinarily decode
  // only on activation. An explicit conversion restores all blocks.
  if(stored_compressed && !options_.frontier.compressed)
    for(auto& block : row_jobs_)
      if(FrontierStorage::packed(block)) {
        std::vector<std::uint64_t> plain;
        FrontierStorage::unpack(block, plain);
        block.swap(plain);
      }
}

inline void Solver::validate_loaded_state() const {
  if(height_ < geometry_.short_window()) {
    throw std::runtime_error("checkpoint height is shorter than its geometry lookback");
  }
  if(exhausted_) {
    if(completion_at_current_row_ || !slices_.empty() || pair_gates_ready_ || !pair_gates_.empty() || bcaf_clause_begin_depth_ != 0) {
      throw std::runtime_error("exhausted checkpoint contains live search state");
    }
    return;
  }
  if(slices_.size() != width_ - 1U || pair_gates_.size() + 1U != slices_.size() || pair_gate_depth_ != height_) {
    throw std::runtime_error("checkpoint search-state dimensions are inconsistent");
  }
  for(const auto& slice : slices_) {
    if(slice.depth() != height_) {
      throw std::runtime_error("checkpoint slice depth does not match its row");
    }
  }
  if(bcaf_clause_begin_depth_ == 0) {
    if(std::ranges::any_of(slices_, [](const SuccinctSliceTree& slice) { return slice.bcaf_clauses_present(); }))
      throw std::runtime_error("implicit checkpoint has BCAF payloads without a first clause depth");
  } else {
    if(!options_.bcaf || bcaf_clause_begin_depth_ < geometry_.long_window() || bcaf_clause_begin_depth_ > height_ ||
       std::ranges::any_of(slices_, [&](const SuccinctSliceTree& slice) {
         return !slice.bcaf_clauses_present() || slice.bcaf_first_child_depth() != bcaf_clause_begin_depth_;
       }))
      throw std::runtime_error("implicit checkpoint has inconsistent BCAF clause payloads");
  }
}

inline void Solver::validate_partition_constraint() const {
  if(!options_.partition_constraint.has_value())
    return;
  const auto& partition = *options_.partition_constraint;
  if(exhausted_ || slices_.empty())
    throw std::runtime_error("cannot apply a partition to an exhausted checkpoint");
  if(partition.source != loaded_checkpoint_fingerprint_)
    throw std::runtime_error("partition spec checkpoint fingerprint mismatch");
  if(partition.height != height_ || partition.slice >= slices_.size())
    throw std::runtime_error("partition spec checkpoint dimensions mismatch");
  const auto& tree = slices_[static_cast<std::size_t>(partition.slice)];
  if(partition.source_leaves != tree.leaf_count() || partition.part_count < 2U || partition.part_index >= partition.part_count ||
     partition.first_leaf >= partition.past_leaf || partition.past_leaf > partition.source_leaves || !valid_search_name(partition.search_name)) {
    throw std::runtime_error("partition spec has an invalid leaf range or identity");
  }
}

template <class Tags> inline void Solver::apply_partition_restriction(std::size_t position, Tags& tags) const {
  if(!options_.partition_constraint.has_value() || options_.partition_constraint->slice != position)
    return;
  const auto& partition = *options_.partition_constraint;
  const auto& tree = slices_[position];
  Node expansion = 0;
  if(tree.leaf_count() == partition.source_leaves) {
    expansion = 1;
  } else if(expanded_uniform_tail_ && partition.source_leaves <= std::numeric_limits<Node>::max() / 4U && tree.leaf_count() == 4U * partition.source_leaves) {
    expansion = 4;
  } else {
    throw std::logic_error("partitioned slice shape changed before its restriction was applied");
  }
  const auto first = tree.leaf_begin() + expansion * partition.first_leaf;
  const auto past = tree.leaf_begin() + expansion * partition.past_leaf;
  tags.clear_range(tree.leaf_begin(), first);
  tags.clear_range(past, tree.leaf_end());
}

[[nodiscard]] inline std::filesystem::path Solver::checkpoint_path() const {
  return std::filesystem::path(options_.savedir) /
    (options_.search_name + "_" + (options_.checkpoint_seconds ? "latest" : std::to_string(height_)));
}

inline void Solver::save_checkpoint() {
  if(options_.save_mode == SaveMode::None || last_checkpoint_height_ == height_) {
    return;
  }
  if(options_.partition_constraint.has_value())
    throw std::runtime_error("cannot save before the pending partition restriction has been applied");
  const auto path = checkpoint_path();
  auto temporary = path;
  temporary += ".tmp";
  {
    // Reaching the frontier RSS limit is itself a reason to save.
    // Avoid allocating two more 8 MiB buffers on that path.
    const bool frontier = options_.return_plan == ReturnPlan::Frontier;
    const auto buffer = frontier && memory_cap_reached_ ? compact_buffer_size_ : checkpoint_buffer_size_;
    std::vector<char> stream_buffer(buffer);
    std::ofstream output;
    output.rdbuf()->pubsetbuf(stream_buffer.data(), static_cast<std::streamsize>(stream_buffer.size()));
    output.open(temporary, std::ios::binary | std::ios::out | std::ios::trunc);
    if(!output) {
      throw std::runtime_error("cannot open checkpoint for writing: " + temporary.string());
    }
    CheckpointWriter writer(output, buffer);
    writer.bytes(checkpoint_magic_.data(), checkpoint_magic_.size());
    const bool adaptive = options_.return_plan != ReturnPlan::Fixed;
    writer.u32(frontier ? frontier_checkpoint_version_ : adaptive ? adaptive_checkpoint_version_ : checkpoint_version_);
    write_config(writer, options_);
    if(adaptive) {
      writer.boolean(use_row_cycle_);
      if(frontier) {
        const auto& f = options_.frontier;
        writer.u32(f.step);
        writer.u32(f.lookahead);
        writer.u32(f.target);
        writer.u32(f.cache);
        writer.u32(static_cast<unsigned>(f.order));
        writer.u32(f.compressed ? frontier_zstd_encoding_ : 0x46524e58U);
        writer.u32(f.pairs);
        writer.u32(frontier_progress_.probe);
        writer.u64(frontier_progress_.goal);
      }
      writer.u32(options_.return_by);
      writer.u32(options_.probe_returns);
      writer.boolean(options_.terminal_rows.has_value());
      if(options_.terminal_rows)
        writer.u32(*options_.terminal_rows);
      writer.u32(options_.boundary_rows);
      writer.u32(options_.boundary_gap);
      writer.u32(options_.rolling_cover);
      writer.u32(options_.return_strip);
      writer.u32(options_.checkpoint_seconds);
      writer.u64(return_cut_);
      writer.u64(probe_cut_);
      writer.u64(confirmed_through_);
      writer.u64(0); // Reserved depth field in version 8.
      writer.u64(row_choices_);
      writer.u64(row_kept_);
      writer.u64(row_jobs_.size());
      for(const auto& job : row_jobs_)
        writer.vector_u64(job);
    }
    writer.boolean(exhausted_);
    writer.boolean(completion_at_current_row_);
    writer.u64(width_);
    writer.u64(height_);
    writer.u64(slices_.size());
    writer.boolean(true);
    writer.u64(bcaf_clause_begin_depth_);
    for(const auto& slice : slices_) {
      writer.u64(slice.depth());
      writer.u64(slice.node_count());
      writer.vector_u64(slice.checkpoint_levels());
      writer.vector_u64(slice.checkpoint_words());
      writer.vector_u8(slice.bcaf_checkpoint_bytes());
    }
    writer.boolean(pair_gates_ready_);
    writer.u64(pair_gate_depth_);
    writer.u64(pair_gates_.size());
    for(const auto& gate : pair_gates_) {
      writer.u64(gate.bit_count);
      writer.u64(0);
      writer.vector_u64({});
      writer.u64(gate.index_depth);
      writer.vector_u64(gate.index_starts);
      writer.vector_u64(gate.index_paths);
    }
    writer.finish();
    output.close();
    if(!output) {
      throw std::runtime_error("cannot finish checkpoint: " + temporary.string());
    }
  }
  std::error_code error;
  std::filesystem::rename(temporary, path, error);
  if(error) {
    throw std::runtime_error("cannot replace checkpoint " + path.string() + ": " + error.message());
  }
  last_checkpoint_height_ = height_;
  std::cout << "checkpoint saved: " << path.string();
  if(use_row_cycle_)
    std::cout << " (" << row_choices_ << " choices, " << row_jobs_.size() << " jobs, deepest " << deepest_prefix_ << ')';
  if(options_.return_plan == ReturnPlan::Frontier && !row_jobs_.empty()) {
    std::uint64_t count = 0;
    for(const auto& block : row_jobs_)
      count += block[1];
    std::cout << " frontier=" << row_jobs_.front()[0];
    if(row_jobs_.front()[0] != row_jobs_.back()[0])
      std::cout << ".." << row_jobs_.back()[0];
    std::cout << " prefixes=" << count;
    if(frontier_progress_.goal > row_jobs_.front()[0])
      std::cout << " goal=" << frontier_progress_.goal;
  }
  std::cout << std::endl;
}

inline void Solver::write_status(std::string_view reason, int exit_status) const {
  if(options_.status_output.empty())
    return;
  const std::filesystem::path path(options_.status_output);
  if(last_checkpoint_height_ == height_ && paths_alias(path, checkpoint_path()))
    throw std::runtime_error("status output would overwrite the completed checkpoint");
  auto temporary = path;
  temporary += ".tmp";
  if((last_checkpoint_height_ == height_ && paths_alias(temporary, checkpoint_path())) || paths_alias(temporary, options_.loadfile) ||
     paths_alias(temporary, partition_specfile_) || paths_alias(temporary, options_.partial_output) || paths_alias(temporary, options_.stats_output)) {
    throw std::runtime_error("status temporary output would overwrite another search artifact");
  }
  std::ofstream output(temporary, std::ios::out | std::ios::trunc);
  if(!output)
    throw std::runtime_error("cannot open status output: " + temporary.string());
  auto json_string = [&](std::string_view value) {
    output << '"';
    constexpr char hex[] = "0123456789abcdef";
    for(const unsigned char ch : value) {
      switch(ch) {
      case '"': output << "\\\""; break;
      case '\\': output << "\\\\"; break;
      case '\b': output << "\\b"; break;
      case '\f': output << "\\f"; break;
      case '\n': output << "\\n"; break;
      case '\r': output << "\\r"; break;
      case '\t': output << "\\t"; break;
      default:
        if(ch < 0x20U)
          output << "\\u00" << hex[ch >> 4U] << hex[ch & 0x0fU];
        else
          output << static_cast<char>(ch);
      }
    }
    output << '"';
  };

  output << "{\n  \"version\": 1,\n  \"reason\": ";
  json_string(reason);
  output << ",\n  \"exit_status\": " << exit_status << ",\n  \"height\": " << height_ << ",\n  \"w_position\": " << geometry_.w_position(height_)
         << ",\n  \"position\": ";
  json_string(geometry_.position_string(height_));
  output << ",\n  \"search_name\": ";
  json_string(options_.search_name);
  output << ",\n  \"exhausted\": " << (exhausted_ ? "true" : "false") << ",\n  \"completion\": "
         << (completion_at_current_row_ ? "true" : "false") << ",\n  \"partition_pending\": "
         << (options_.partition_constraint.has_value() ? "true" : "false") << ",\n  \"max_rss_bytes\": " << getMaxRSS()
         << ",\n  \"memory_cap_bytes\": " << options_.max_rss_bytes << ",\n  \"halt_w_position\": ";
  if(options_.halt_height < 0)
    output << "null";
  else
    output << options_.halt_height;
  if(options_.return_by)
    output << ",\n  \"return_by_w_position\": " << options_.return_by;
  if(options_.probe_returns)
    output << ",\n  \"probe_interval\": " << options_.probe_returns;
  if(options_.return_plan != ReturnPlan::Fixed)
    output << ",\n  \"return_engine\": \"" << (options_.return_plan == ReturnPlan::Frontier ? "frontier" :
                                                     use_row_cycle_ ? "rows" : "slices") << "\"";
  if(options_.return_plan != ReturnPlan::Fixed) {
    std::size_t units = row_jobs_.size();
    if(!use_row_cycle_)
      for(const auto& slice : slices_)
        units = std::max<std::size_t>(units, slice.leaf_count());
    output << ",\n  \"partition_units\": " << units << ",\n  \"workers\": " << options_.worker_count;
  }
  if(use_row_cycle_)
    output << ",\n  \"deepest_prefix\": " << deepest_prefix_ << ",\n  \"choices\": " << row_choices_
           << ",\n  \"kept\": " << row_kept_;
  if(row_phase_trials_)
    output << ",\n  \"phase_trials\": " << row_phase_trials_;
  if(confirmed_through_)
    output << ",\n  \"no_return_through_w_position\": " << confirmed_through_;
  if(options_.return_plan == ReturnPlan::Frontier) {
    std::uint64_t count = 0;
    std::map<std::size_t, std::uint64_t> levels;
    for(const auto& block : row_jobs_) {
      if(block.size() < 2)
        throw std::runtime_error("invalid frontier block in status");
      count += block[1];
      levels[block[0]] += block[1];
    }
    const auto depth = count ? row_jobs_.front().at(0) : height_;
    output << ",\n  \"frontier_height\": " << depth << ",\n  \"frontier_count\": " << count
           << ",\n  \"frontier_lookahead\": " << frontier_progress_.probe;
    if(count && frontier_progress_.goal > depth)
      output << ",\n  \"frontier_goal\": " << frontier_progress_.goal;
    if(count && row_jobs_.back().at(0) != depth)
      output << ",\n  \"frontier_next_height\": " << row_jobs_.back().at(0);
    output << ",\n  \"frontier_levels\": {";
    for(auto [h, n] : levels)
      output << (h == depth ? "" : ", ") << '"' << h << "\": " << n;
    output << '}';
  } else if(options_.terminal_search())
    output << ",\n  \"frontier_height\": " << (slices_.empty() ? height_ : slices_.front().depth());
  output << ",\n  \"checkpoint\": ";
  if(last_checkpoint_height_ == height_) {
    json_string(std::filesystem::absolute(checkpoint_path()).lexically_normal().string());
  } else {
    output << "null";
  }
  output << "\n}\n";
  output.close();
  if(!output)
    throw std::runtime_error("cannot finish status output: " + temporary.string());
  std::error_code error;
  std::filesystem::rename(temporary, path, error);
  if(error) {
    // rename() does not replace an existing destination on every supported
    // platform.  Status files are explicit disposable outputs, so use the
    // non-atomic fallback only there.
    error.clear();
    if(std::filesystem::is_directory(path, error) && !error)
      throw std::runtime_error("status output path is a directory: " + path.string());
    error.clear();
    std::filesystem::remove(path, error);
    error.clear();
    std::filesystem::rename(temporary, path, error);
  }
  if(error)
    throw std::runtime_error("cannot replace status output " + path.string() + ": " + error.message());
}

inline int Solver::finish(int status, std::string_view reason) {
  const bool completed_search = reason == "completion" || reason == "exhausted" || reason == "bounded";
  if(options_.trial_seconds && !completed_search) {
    trial_abandoned_ = true;
    return status;
  }
  // A witness may have been found by a speculative join, beyond the
  // stored frontier. Only unfinished adaptive work is resumable.
  if(completed_search && options_.return_plan != ReturnPlan::Fixed)
    last_checkpoint_height_.reset();
  else if(options_.save_mode != SaveMode::None && (options_.save_mode != SaveMode::Pause || !completed_search))
    save_checkpoint();
  write_status(reason, status);
  return status;
}

inline int Solver::finish_interrupted() {
  if(use_row_cycle_) {
    if(options_.save_mode == SaveMode::None)
      std::cout << "row search interrupted, exiting without checkpoint\n";
    else
      std::cout << "row search interrupted, " << row_jobs_.size() << " pending jobs\n";
    return finish(130, "interrupted");
  }
  if(options_.partition_constraint.has_value()) {
    std::cout << "interrupt requested before the pending partition restriction was applied; exiting without checkpoint\n";
    write_status("interrupted", 130);
    return 130;
  }
  std::cout << "interrupt requested; saving completed row " << height_ << " and exiting\n";
  return finish(130, "interrupted");
}

} // namespace rlife::llsss
