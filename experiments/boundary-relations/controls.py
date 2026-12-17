"""Build isolated boundary-search controls from a native Make build (Linux)."""

import argparse
import os
from pathlib import Path
import subprocess


def change(source, before, after):
    if source.count(before) != 1:
        raise ValueError(f"control is out of sync with the solver at {before!r}")
    return source.replace(before, after)


def larger_phases(cpp, header):
    # Four positions per phase, hence sixteen possible values. Use the
    # same 64-bit domain for up to four phases. A link now needs 256 bits.
    # Leave the automaton on earlier bits unchanged (one byte per phase).
    header = change(header, "  using Links = std::array<Word, 8>;", """  struct Link {
    std::array<std::uint16_t, 16> rows{};
    Link& operator|=(const Link& b) {
      for(unsigned i = 0; i < rows.size(); ++i)
        rows[i] |= b.rows[i];
      return *this;
    }
    explicit operator bool() const {
      unsigned any = 0;
      for(auto x : rows)
        any |= x;
      return any;
    }
  };
  using Links = std::array<Link, 4>;""")
    for before, after in (
        ("zero_column = 0x0101010101010101ULL", "zero_column = 0x0001000100010001ULL"),
        ("std::array<unsigned, 8> pack", "std::array<unsigned, 16> pack"),
        ("std::vector<std::uint8_t> permits", "std::vector<std::uint16_t> permits"),
        ("std::vector<Word> support", "std::vector<Link> support"),
        ("static_cast<std::uint8_t>((1U << limit)", "static_cast<std::uint16_t>((1U << limit)"),
        ("std::array<std::uint8_t, 1024> table", "std::array<std::uint16_t, 1024> table"),
        ("link |= Word{1} << (8 * u + v);", "link.rows[u] |= 1U << v;"),
        ("period_ > 8 || rows_ > 3 * period_", "period_ > 4 || rows_ > 4 * period_"),
        ("std::popcount(factors_[j].free) > 3", "std::popcount(factors_[j].free) > 4"),
        ("best = 9", "best = 17"),
        ("domain >> (8 * t)) & 255U", "domain >> (16 * t)) & 65535U"),
        ("(link[t] >> (8 * val)) & (domain >> (8 * next)) & 255U", "link[t].rows[val] & (domain >> (16 * next))"),
        ("domain >> (8 * first)) & 255U", "domain >> (16 * first)) & 65535U"),
        ("any.fill(~Word{0});", "for(auto& x : any) x.rows.fill(65535U);"),
        ("choice_a |= Word{bits} << (8 * t);", "choice_a |= Word{bits} << (16 * t);"),
    ):
        header = change(header, before, after)
    cpp = change(cpp, "item.domain & (Word{1} << (8 * t))", "item.domain & (Word{1} << (16 * t))")
    cpp = change(cpp, "if(options_.terminal_rows && *options_.terminal_rows > 3ULL * p)",
                 "if(p > 4 || (options_.terminal_rows && *options_.terminal_rows > 4ULL * p))")
    cpp = change(cpp, "--terminal-rows exceeds three times the period",
                 "large phase experiment needs p <= 4 and at most 4p rows")
    return cpp, header


def archive_layers(cpp, mirror):
    start = "  [[nodiscard]] std::optional<Board> " + ("reflected" if mirror else "layered") + "() {"
    begin = cpp.index(start)
    end = cpp.index("\n  }\n", begin) + len("\n  }\n")
    body = cpp[begin:end]
    body = change(body, "    std::vector<std::vector<Item>> states(n);", """    Archive saved(n);
    std::vector<std::vector<Item>> states(n);""")
    step = "      states[j - 1] = layer(j - 1, states[j]);"
    save = "      if(j > rev)\n        archive(j, states[j], saved);" if mirror else "      archive(j, states[j], saved);"
    body = change(body, step, step + "\n" + save)
    back = "item = states[i + 1][item.next];"
    access = "saved[i + 1][item.next].restore()"
    if mirror:
        access = "i + 1 <= rev ? states[i + 1][item.next] : " + access
    body = change(body, back, "item = " + access + ";")
    return cpp[:begin] + Path(__file__).with_name("trace_layers.inc").read_text() + body + cpp[end:]


def walk_variant(build, output, name):
    # Try the rolling search's learned pair tables in a regular slice sweep.
    src = build / "src/rlife"
    cpp = (src / "boundary_search.cpp").read_text()
    cpp = '#include "pair_walks.hpp"\n' + cpp
    cpp = change(cpp, "  std::vector<ReturnStrip> strips;", """  std::vector<ReturnStrip> strips;
  std::vector<experiment::PairWalks> walks;""")
    cpp = change(cpp, "Plane& plane, const ReturnStrip& table) const {",
                 "Plane& plane, const auto& table) const {")
    cpp = change(cpp, "    if(const auto* table = strip(i, 2))", """    if constexpr(K == 3) {
      const auto& walks = s.boundary_search_->walks;
      if(i < walks.size() && h >= walks[i].prefix_rows())
        filter_pairs(i, plane, walks[i]);
    }
    if(const auto* table = strip(i, 2))""")
    block = "1" if name == "walks" else "2"
    cpp = change(cpp, "  build(boundary_search_->single);", """  if(rows == 3 && options_.loadfile.empty() &&
     options_.right_edge == EdgeMode::Background && magic_background(options_.start, 0).width &&
     !geometry_.diagonal() && geometry_.subtile_count == 1 && geometry_.period <= 4 &&
     width_ >= 3 && width_ <= 64 && geometry_.displacement > 0 && geometry_.displacement < geometry_.period &&
     (options_.left_edge == EdgeMode::Background || options_.left_edge == EdgeMode::Odd ||
      options_.left_edge == EdgeMode::Even) && rule_.accepts(0)) {
    experiment::StripTables t(rule_, geometry_, width_, options_.left_edge, BLOCK);
    t.refine(12, false);
    for(unsigned i = 0; i + 1 < t.pairs; ++i)
      boundary_search_->walks.emplace_back(t, i);
    if(options_.phase_timings)
      std::cerr << "Pair walks " << t.pairs << " block " << t.block << " arcs " << t.total() << '\\n';
  }
  build(boundary_search_->single);""".replace("BLOCK", block))
    dst = output / name
    dst.mkdir()
    source = dst / "boundary_search.cpp"
    source.write_text(cpp)
    compiler = os.environ.get("CXX", "g++")
    obj = dst / "boundary_search.o"
    subprocess.run([compiler, "-O3", "-DNDEBUG", "-std=c++20", "-march=native", "-Wall", "-Wextra",
                    "-Wpedantic", "-I", src, "-I", Path(__file__).resolve().parent,
                    "-c", source, "-o", obj], check=True)
    subprocess.run([compiler, build / "src/main.o", src / "partition.o", obj, src / "terminal_search.o",
                    src / "indexed_executor.o", "-fopenmp", "-o", dst / "rlife"], check=True)


def cache_failures(cpp, header):
    # A rejection before consulting old D cannot depend on the rest of
    # the prefix. Save only these negative answers. Each buffer lives
    # for exactly one layer and is visited by one worker at a time.
    header = change(header, "  struct Prefix {", """  struct Prefix {
    Word triple = 0;
    bool fits = false;""")
    header = change(header, "    Prefix result;", """    Prefix result;
    if(3 * lookback_ + rows_ <= 64) {
      result.triple = ((((Word{c} << lookback_) | b) << lookback_) | a) << rows_;
      result.fits = true;
    }""")
    cpp = change(cpp, "    Word visits = 0, reused = 0, new_edges = 0;", """    Word visits = 0, reused = 0, new_edges = 0;
    std::vector<std::pair<Word, Word>> failed;
    Word hits = 0, writes = 0;""")
    cpp = change(cpp, "    const auto prefix = plan.prefix(end);", """    const auto prefix = plan.prefix(end);
    if(prefix.fits && !border && buf.failed.empty())
      buf.failed.resize(4096);""")
    cpp = change(cpp, "      plan.extend(prefix, item.domain, item.column, border, history, [&](Word domain, unsigned b) {",
                 """      const std::pair<Word, Word> key{prefix.triple | item.column, item.domain};
      const Word mixed = (key.first * 0x9e3779b97f4a7c15ULL) ^ (key.second * 0x94d049bb133111ebULL);
      const auto slot = mixed >> 52;
      bool independent = prefix.fits && !border;
      if(independent && buf.failed[slot] == key) {
        ++buf.hits;
        continue;
      }
      auto consult = [&] { independent = false; return history(); };
      plan.extend(prefix, item.domain, item.column, border, consult, [&](Word domain, unsigned b) {
        independent = false;""")
    cpp = change(cpp, """          buf.output.push_back({pair, entry});
        return false;
      });""", """          buf.output.push_back({pair, entry});
        return false;
      });
      if(independent) {
        buf.failed[slot] = key;
        ++buf.writes;
      }""")
    cpp = change(cpp, "    Word visits = 0, generated = 0, reused = 0;",
                 "    Word visits = 0, generated = 0, reused = 0, hits = 0, writes = 0;")
    cpp = change(cpp, "      count.reused += part.reused;", """      count.reused += part.reused;
      count.hits += part.hits;
      count.writes += part.writes;""")
    cpp = change(cpp, '<< " reused " << count.reused', '''<< " reused " << count.reused
                << " hits " << count.hits << " writes " << count.writes''')
    return cpp, header


def adjacent_phases(cpp, header):
    # Check two adjacent domains for compatibility before traversing the
    # full cycle. A nonempty unrestricted 8 by 8 table can still be empty
    # on the subset selected by this suffix.
    header = change(header, "bool border, History histories, Emit emit) const {",
                    "bool border, History histories, Word& blocked, Emit emit) const {")
    header = change(header, """      if(!link[t])
        return;""", """      if(!link[t])
        return;
      const auto next = t + 1 == period_ ? 0 : t + 1;
      const auto limb = (choice_b >> (8 * t)) & 255U;
#if defined(__BMI2__)
      const Word rows = _pdep_u64(limb, zero_column) * 255;
#else
      Word rows = 0;
      for(unsigned v = limb; v; v &= v - 1)
        rows |= Word{255} << (8 * std::countr_zero(v));
#endif
      const Word cols = ((choice_b >> (8 * next)) & 255U) * zero_column;
      if(!(link[t] & rows & cols)) {
        ++blocked;
        return;
      }""")
    cpp = change(cpp, "item.column, border, history, [&]", "item.column, border, history, buf.blocked, [&]")
    cpp = change(cpp, "reused = 0, new_edges = 0;", "reused = 0, new_edges = 0, blocked = 0;")
    cpp = change(cpp, "generated = 0, reused = 0;", "generated = 0, reused = 0, blocked = 0;")
    cpp = change(cpp, "      count.reused += part.reused;",
                 "      count.reused += part.reused;\n      count.blocked += part.blocked;")
    cpp = change(cpp, '<< " reused " << count.reused', '<< " reused " << count.reused << " blocked " << count.blocked')
    return cpp, header


def variant(build, output, name):
    if name in ("walks", "walks2"):
        return walk_variant(build, output, name)
    if name == "walks_layered":
        # Hold the terminal strategy fixed while adding the learned masks.
        src = build / "src/rlife"
        dst = output / name
        dst.mkdir()
        compiler = os.environ.get("CXX", "g++")
        subprocess.run([compiler, build / "src/main.o", src / "partition.o",
                        output / "walks/boundary_search.o", output / "layered/terminal_search.o",
                        src / "indexed_executor.o", "-fopenmp", "-o", dst / "rlife"], check=True)
        return
    # Only this translation unit defines PhaseTail and Solver::TerminalSearch.
    # Edit fresh diagnostic copies, leaving all production sources untouched.
    src = build / "src/rlife"
    cpp = (src / "terminal_search.cpp").read_text()
    header = (src / "phase_tail.hpp").read_text()
    if name in ("large_cap", "mirror_cap", "mirror16"):
        # Hold the two layer limits fixed and double only the cumulative
        # number of retained messages before a retry.
        cpp = change(cpp, "retained > 2 * max_items", "retained > 4 * max_items")
    if name in ("layered", "boxes"):
        # Disable reuse of suffixes across different horizontal positions.
        cpp = change(cpp, "const bool share = h - start <= 32 && s.slices_[n - 2].leaf_count() <= 5000;",
                     "const bool share = false;")
        if name == "boxes":
            start = "  std::vector<Item> layer("
            cpp = change(cpp, start, Path(__file__).with_name("box_counts.inc").read_text() + start)
            cpp = change(cpp, "    report(i, count, result.size());",
                         "    count_boxes(i, result);\n    report(i, count, result.size());")
    elif name == "failures":
        cpp, header = cache_failures(cpp, header)
    elif name == "force_sharing":
        # Retain the actual key-width limit. Disable only the selection
        # heuristic based on the penultimate frontier size.
        cpp = change(cpp, "const bool share = h - start <= 32 && s.slices_[n - 2].leaf_count() <= 5000;",
                     "const bool share = h - start <= 32;")
    elif name == "low_limits":
        # Exercise non-destructive retries with the small reference graphs.
        cpp = change(cpp, "max_items = 16000000;", "max_items = 64;")
        cpp = change(cpp, "max_visits = 1000000000;", "max_visits = 4096;")
        cpp = change(cpp, "batch = 4096;", "batch = 64;")
    elif name == "limb16":
        cpp, header = larger_phases(cpp, header)
    elif name == "compact":
        cpp = archive_layers(cpp, False)
    elif name in ("mirror", "mirror_cap", "mirror16", "mirror_compact"):
        # Only use this algorithm if the search and rule both allow the
        # reflection. The final verification is shared with the solver.
        header = change(header, "  template <class Emit> bool enumerate(", """  Word singleton(unsigned column) const {
    Word bits = 0;
    for(unsigned t = 0; t < period_; ++t)
      bits |= Word{1} << (8 * t + extract(column, factors_[t].free));
    return bits;
  }

  template <class Emit> bool enumerate(""")
        split = "  [[nodiscard]] std::optional<Board> layered() {"
        cpp = change(cpp, split, Path(__file__).with_name("mirror_join.inc").read_text() + "\n" + split)
        cpp = change(cpp, '<< (share ? "shared" : "layered")',
                     '<< (symmetric_query() ? "mirror" : share ? "shared" : "layered")')
        cpp = change(cpp, "auto result = share ? shared() : layered();",
                     "auto result = symmetric_query() ? reflected() : share ? shared() : layered();")
        if name == "mirror16":
            cpp, header = larger_phases(cpp, header)
            header = change(header, "(8 * t + extract(column,", "(16 * t + extract(column,")
        if name == "mirror_compact":
            cpp = archive_layers(cpp, True)
    elif name in ("signature", "roomy", "combined_mask"):
        if name == "roomy":
            # Try to avoid a late retry at the expense of a larger
            # transient relation. This leaves the solver's RSS cap intact.
            cpp = change(cpp, "max_items = 16000000;", "max_items = 64000000;")
            cpp = change(cpp, "max_visits = 1000000000;", "max_visits = 6000000000ULL;")
        # A necessary compatibility mask for the old D bits. This fits
        # into the four bytes of padding at the end of Item on this host.
        header = change(header, "    std::array<unsigned, 8> abc{};",
                        "    unsigned signature = 0;\n    std::array<unsigned, 8> abc{};")
        header = change(header, "      result.abc[t] = extract(a, f.old_a) |",
                        """      result.signature |= 1U << (4 * t + (extract(a, f.old_a) & 3));
      result.abc[t] = extract(a, f.old_a) |""")
        header = change(header, "      if(!border) {", """      unsigned compatible = 0;
      if(!border) {""")
        header = change(header, """          for(; masks; masks &= masks - 1)
            ahead[t] |= f.support[(key << f.a_count) | std::countr_zero(masks)];""",
                        """          // Every surviving old D allows a link between two adjacent
          // phases of A in this product. Keep the low two old D bits,
          // deliberately coalescing eight possibilities into four.
          const auto next = (t + 1 == period_ ? 0 : t + 1);
          const auto limb = (choice_a >> (8 * t)) & 255U;
#if defined(__BMI2__)
          const Word rows = _pdep_u64(limb, zero_column) * 255;
#else
          Word rows = 0;
          for(unsigned v = limb; v; v &= v - 1)
            rows |= Word{255} << (8 * std::countr_zero(v));
#endif
          const Word cols = ((choice_a >> (8 * next)) & 255U) * zero_column;
          for(; masks; masks &= masks - 1) {
            const auto d = std::countr_zero(masks);
            const Word link = f.support[(key << f.a_count) | d] & rows & cols;
            compatible |= static_cast<unsigned>(link != 0) << (4 * t + (d & 3));
            ahead[t] |= link;
          }""")
        header = change(header, "return emit(choice_a, b);", "return emit(choice_a, b, compatible);")
        cpp = change(cpp, "    Id seen : 1;", "    Id seen : 1;\n    Id compatible = ~Id{0};")
        cpp = change(cpp, "    Word visits = 0, reused = 0,", "    Word visits = 0, excluded = 0, reused = 0,")
        cpp = change(cpp, "    Word visits = 0, generated = 0,", "    Word visits = 0, excluded = 0, generated = 0,")
        cpp = change(cpp, "      count.visits += part.visits;",
                     "      count.visits += part.visits;\n      count.excluded += part.excluded;")
        cpp = change(cpp, '<< " reused " << count.reused', '<< " reused " << count.reused << " excluded " << count.excluded')
        cpp = change(cpp, "      if(border && !witness && !item.seen)", """      if(prefix.signature & ~item.compatible) {
        ++buf.excluded;
        continue;
      }
      if(border && !witness && !item.seen)""")
        cpp = change(cpp, "[&](Word domain, unsigned b)", "[&](Word domain, unsigned b, Id compatible)")
        cpp = change(cpp, "static_cast<unsigned>(witness) | item.seen};",
                     "static_cast<unsigned>(witness) | item.seen, compatible};")
    elif name == "concrete":
        # Give the explicit implementation the stronger D test. Emit each
        # individual A that has a D witness, instead of all of D-supported
        # boxes. Feed the same code for sort, deduplication and reconstruction.
        header = change(header, "      if(!border) {", """      auto concrete = [&](unsigned a) {
        Word singleton = 0;
        for(unsigned t = 0; t < period_; ++t)
          singleton |= Word{1} << (8 * t + extract(a, factors_[t].free));
        return emit(singleton, b);
      };
      if(!border) {""")
        header = change(header, """        if(!cycle(choice_a, ahead, [](unsigned) { return true; }))
          return false;
      }
      return emit(choice_a, b);""", """        return cycle(choice_a, ahead, concrete);
      }
      return enumerate(choice_a, concrete);""")
    elif name == "no_history":
        # Retain the D probe, making older D bits independent and free.
        header = change(header, "if(!compile_history(ca, geom, rule, h))", "if(true)")
    elif name == "no_probe":
        # Do not look one column further to the left. The actual check
        # at that column, and all checks on the output, still take place.
        header = change(header, "if(!border) {", "if(false && !border) {")
    elif name not in ("large_cap", "adjacent"):
        raise ValueError(name)
    if name in ("adjacent", "combined_mask"):
        cpp, header = adjacent_phases(cpp, header)

    dst = output / name
    dst.mkdir()
    (dst / "phase_tail.hpp").write_text(header)
    source = dst / "terminal_search.cpp"
    source.write_text(cpp)
    compiler = os.environ.get("CXX", "g++")
    obj = dst / "terminal_search.o"
    subprocess.run([compiler, "-O3", "-DNDEBUG", "-std=c++20", "-march=native", "-Wall", "-Wextra",
                    "-Wpedantic", "-I", src, "-c", source, "-o", obj], check=True)
    subprocess.run([compiler, build / "src/main.o", src / "partition.o", src / "boundary_search.o", obj,
                    src / "indexed_executor.o", "-fopenmp", "-o", dst / "rlife"], check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path, help="directory with Makefile, src/ and matching native Make objects")
    parser.add_argument("output", type=Path, help="new directory outside src/")
    names = ("layered", "concrete", "no_history", "no_probe", "force_sharing", "low_limits", "signature",
             "mirror", "walks", "walks2", "limb16", "roomy", "large_cap", "mirror_cap", "mirror16",
             "compact", "mirror_compact", "walks_layered", "boxes", "failures", "adjacent", "combined_mask")
    parser.add_argument("--only", choices=names, nargs="+", default=names)
    args = parser.parse_args()
    args.output.mkdir(parents=True)
    selected = set(args.only)
    if "walks_layered" in selected:
        selected.update(("layered", "walks"))
    for name in names:
        if name not in selected:
            continue
        print(f"Building {name}", flush=True)
        variant(args.build.resolve(), args.output.resolve(), name)


if __name__ == "__main__":
    main()
