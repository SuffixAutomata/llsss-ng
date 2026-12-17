"""SMT-LIB bindings and local Life equations for shapes.py."""
import ctypes as c
from ctypes.util import find_library
from itertools import product

lib = c.CDLL(find_library("z3"))


def api(name, result, *args):
    f = getattr(lib, 'Z3_' + name)
    f.argtypes = args
    f.restype = result
    return f


p = c.c_void_p
config = api("mk_config", p)()
new = api("mk_context", p, p)
delete = api("del_context", None, p)
query = api("eval_smtlib2_string", c.c_char_p, p, c.c_char_p)


def cell(i, j):
    return f'b{i}_{j}'


def literal(key, value):
    return key if value else '(not ' + key + ')'


def rule(i, j):
    # At most 3 live neighbors, and at least 3 including the center.
    a = ' '.join(cell(i+2*x-y, j+2*(x+y))
                 for x,y in product(range(-1,2), repeat=2) if x or y)
    return (f'(assert (= {cell(i,j+1)} (and ((_ at-most 3) {a}) '
            f'((_ at-least 3) {a} {cell(i,j)}))))')
