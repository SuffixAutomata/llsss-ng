#!/usr/bin/env python3
"""Build isolated controls from the working tree. Requires native Make tools."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import shutil
import subprocess


ROOT = Path(__file__).resolve().parents[2]
ENGINES = {
    "ring": "rows",
    "one_step": "rows",
    "far_only": "rows",
    "at_zero": "rows",
    "always": "rows",
    "unrestricted": "rows",
    "two_rows": "rows",
    "no_context": "slices",
    "layered": "slices",
    "regular": "slices",
    "forward": "rows",
    "chronological": "rows",
    "adjacent": "rows",
    "one_lower": "rows",
    "prior_transfer": "rows",
}


def change(text, old, new):
    if text.count(old) != 1:
        raise ValueError(f"solver changed at {old!r}")
    return text.replace(old, new)


def prior_transfer(text):
    """Restore the earlier arithmetic at the same cut, with identical row choices."""
    # Keep the common table layout. For two middle cells use four scalar
    # words. For three, enumerate literal Y strings and extract possible U
    # pairs at each end. The new matrices are unused in the latter case.
    a = text.index("    } else {\n#if defined(__AVX2__)", text.index("  bool join("))
    b = text.index("\n    }\n  }\n\nprivate:", a)
    text = text[:a] + """    } else if constexpr(Gap == 2) {
      Word match = 0;
      for(unsigned d = 0; d < 4; ++d)
        match |= spread_[(right >> (4 * d)) & 15] & forward_[mx][0][d];
      return ((left * 0x0001000100010001ULL) & reverse_[abz][0] & match) != 0;
    } else {
      if(!left || !right)
        return false;
      auto pairs = [](unsigned overlaps, unsigned y) {
#if defined(__BMI2__)
        return _pext_u32(overlaps >> y, 0x1111);
#else
        return (((overlaps >> y) & 0x1111U) * 0x1248U >> 12) & 15U;
#endif
      };
      for(auto ys = inverse_[abz]; ys; ys &= ys - 1) {
        const auto y = std::countr_zero(ys);
        if(pairs(left, y & 3) & possible(w * mx + ((y >> 1) & (w - 1)), pairs(right, y >> Gap)))
          return true;
      }
      return false;""" + text[b:]
    # Compute both overlap masks before the join and pass all high
    # assignments to inverse_if, as before the early right-edge checks.
    a = text.index("      // The background edge frequently")
    b = text.index("\n    }", a)
    text = text[:a] + """      return middle_.join(middle_key(m, x), middle_key(a, b, z),
                          overlaps(l.data(), us), overlaps(r.data(), vs));""" + text[b:]
    a = text.index("    // With middle cells, a single right input")
    b = text.index("    inverse_if(a, b, z,", a)
    text = change(text[:a] + text[b:], "}, emit, permit);", "}, emit);")
    return change(text, "emit, links.right.allowed[pair]);", "emit);")


def edit(name, directory):
    src = directory / "src" / "rlife"
    module = src / ("row_search.cpp" if ENGINES[name] == "rows" else "terminal_search.cpp")
    code = module.read_text()
    if ENGINES[name] == "rows":
        # Keep each edit local to one translation unit in the copied build.
        search = (src / "row_search.hpp").read_text().removeprefix("#pragma once\n")
        code = change(code, '#include "row_search.hpp"', search)
    if name == "prior_transfer":
        header = src / "row_projection.hpp"
        header.write_text(prior_transfer(header.read_text()))
    elif name in ("forward", "chronological", "adjacent", "one_lower"):
        support = (src / "row_support.hpp").read_text()
        if name == "one_lower":
            support = change(support, "const bool deeper = ", "const bool deeper = false && ")
        else:
            support = change(support, "conditional_(p_ == 8 && order.k == 3)", "conditional_(false)")
        if name in ("forward", "chronological"):
            support = change(support, "if(adjacent_ &&", "if(false && adjacent_ &&")
        if name == "forward":
            support = change(support, "if(!initial && step == 1 &&", "if(false && !initial && step == 1 &&")
        (src / "variant.inc").write_text(support)
        code = change(code, '#include "row_support.hpp"', '#include "variant.inc"')
    elif name in ("ring", "one_step", "far_only"):
        support = (src / "row_support.hpp").read_text()
        if name == "ring":
            # Keep the ordinary two transfers and forward propagation.
            support = change(support, "if constexpr(Words <= 16)", "if constexpr(false)")
        elif name == "far_only":
            # Fall back to ordinary propagation at 4p instead of 2p.
            support = change(support, "if(p_ >= 7 && free > 2U * p_)", "if(false)")
        else:
            # Keep the stronger local join, forget its conditional
            # lower rows before the following time phase consumes them.
            support = change(support, "child.incoming[to] = &child.generated;", "")
            support = change(support, "child.generated.push_back({static_cast<Row>(m), kept_n});", "")
        (src / "variant.inc").write_text(support)
        code = change(code, '#include "row_support.hpp"', '#include "variant.inc"')
    elif name in ("at_zero", "always", "unrestricted", "two_rows"):
        code = change(code, "schedule.try_join(static_cast<unsigned>(free), p_, counts)",
                      "true" if name == "always" else "free == 0")
        if name in ("unrestricted", "two_rows"):
            # Use the ordinary (position-independent) evolution tables
            # until the chosen number of rows is left in that phase.
            header = src / "row_cycle.hpp"
            gate = "  const auto v = u + order.p;"
            when = "" if name == "unrestricted" else "if(v < remaining) "
            header.write_text(change(header.read_text(), gate, gate + "\n  " + when + "return 0;"))
            if name == "unrestricted":
                code = change(code, "rule, options.left_edge, bits, options.return_by != 0)",
                              "rule, options.left_edge, bits, false)")
    elif name == "no_context":
        # Retain the per-phase history test. Omit old-predecessor lookups.
        code = change(code, "if(s.options_.return_plan == ReturnPlan::Fixed || !i || h > 256)",
                      "if(true)")
    elif name == "layered":
        code = change(code, "const bool share = h - start <= 32 && s.slices_[n - 2].leaf_count() <= 5000;",
                      "const bool share = false;")
    elif name == "regular":
        # Keep the ordinary automatic spacing even near the RSS cap.
        header = src / "return_schedule.hpp"
        gate = "return cap && resident >="
        header.write_text(change(header.read_text(), gate, "return false && cap && resident >="))
    else:
        raise ValueError(name)
    module.write_text(code)
    module.with_suffix(".o").unlink()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--jobs", type=int, default=3)
    parser.add_argument("--variants", default=",".join(ENGINES))
    args = parser.parse_args()
    variants = args.variants.split(",")
    if args.jobs <= 0 or len(set(variants)) != len(variants) or not set(variants) <= ENGINES.keys():
        parser.error(f"expected positive jobs and distinct controls from {','.join(ENGINES)}")
    base = args.output / "original"
    base.mkdir(parents=True, exist_ok=False)
    shutil.copy2(ROOT / "Makefile", base)
    shutil.copytree(ROOT / "src", base / "src", ignore=shutil.ignore_patterns("*.o", "*.d"))
    subprocess.run(["make", "-C", base, f"-j{args.jobs}"], check=True)

    def build(name):
        path = args.output / name
        shutil.copytree(base, path)
        edit(name, path)
        subprocess.run(["make", "-C", path, "-j1"], check=True)

    # Most controls need only a single object file. Parallelize over
    # independent copies while keeping the same global compiler budget.
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        list(pool.map(build, variants))


if __name__ == "__main__":
    main()
