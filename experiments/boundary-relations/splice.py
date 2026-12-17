"""Counterexample to merging slices by their last 2p rows alone.

Run with python3 -B splice.py. A hex digit is a flattened row. The low
bit lies on the odd mirror. Columns 4 and 5 are always zero. The pair
of columns at the interface is 1,2 in zero-based indexing.
"""

from collections import deque
from functools import lru_cache

from rolling_oracle import shortest


RULE = "B35678/S0238"
A = "000013669CA61740374788A5106743DF021122578E9013234465309E"
B = "000013669CA617403747B71302310321146743DF021146743DF02117"
ENDING = "730521110000"
ZERO = (0,) * 4


def rows(word):
    return tuple(int(c, 16) for c in word)


@lru_cache(None)
def evolve(top, middle, bottom):
    result = 0
    for x in range(6):
        state = middle >> x & 1
        total = sum(row >> abs(j) & 1 for row in (top, middle, bottom)
                    for j in range(x - 1, x + 2))
        if total - state in ({3, 5, 6, 7, 8}, {0, 2, 3, 8})[state]:
            result |= 1 << x
    return result


def valid(trace):
    return all(evolve(trace[q - 4], trace[q - 2], trace[q]) == trace[q - 1]
               for q in range(4, len(trace)))


def extra(q, depth):
    if not depth:
        return ()
    for x in range(16):
        if valid(q + (x,)):
            rest = extra(q[1:] + (x,), depth - 1)
            if rest is not None:
                return (x,) + rest
    return None


def reachable():
    seen = {ZERO}
    todo = deque(seen)
    while todo:
        q = todo.popleft()
        for x in range(16):
            if not valid(q + (x,)):
                continue
            other = q[1:] + (x,)
            if other == ZERO and q != ZERO:
                raise ValueError("real nonempty return")
            if other not in seen:
                seen.add(other)
                todo.append(other)
    return seen


def main():
    a, b, suffix = map(rows, (A, B, ENDING))
    if len(a) != len(b) or a[:5] != b[:5] or a[:4] != ZERO or not a[4]:
        raise ValueError("bad initial blank or witness")
    for prefix in (a, b):
        if not valid(prefix) or extra(prefix[-4:], 3) is None:
            raise ValueError("a prefix fails before the cut or has no three-row extension")
    same = [((x ^ y) & 6) == 0 for x, y in zip(a, b)]
    if not all(same[-4:]) or all(same):
        raise ValueError("expected equal recent pair histories and distinct complete histories")
    mix = tuple((x & 7) | (y & 8) for x, y in zip(a, b))
    key = mix[-4:]
    if valid(mix) or not valid(key + suffix) or suffix[-4:] != ZERO:
        raise ValueError("expected a broken past and a valid return from the spliced key")
    seen = reachable()
    if a[-4:] not in seen or b[-4:] not in seen or key in seen:
        raise ValueError("unexpected prefix reachability")
    result = shortest(RULE, 1, 2, 6, "odd", "bg")
    if result[0] != "exhausted" or result[2] != len(seen):
        raise ValueError(("disagreement with whole-row oracle", result))
    print(f"{RULE}, c/2 odd, width 6, cut at {len(a)}")
    print(f"{A[-4:]} and {B[-4:]} agree on x=1,2. Each extends by three more rows.")
    print(f"The mixed window {''.join(format(x, 'X') for x in key)} admits {ENDING}.")
    print(f"Unreachable window. The real graph exhausts after {len(seen)} states with no return.")


if __name__ == "__main__":
    main()
