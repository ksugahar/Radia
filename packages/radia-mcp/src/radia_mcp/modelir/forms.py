"""Parse and evaluate the bounded expression language for standard forms."""

import ast
import json
from importlib.resources import files


FUNCTIONS = {
    "grad": 1, "div": 1, "curl": 1, "dot": 2, "inner": 2, "cross": 2,
    "outer": 2, "matmul": 2, "transpose": 1, "trace": 1, "det": 1,
    "inv": 1, "sym": 1, "identity": 1, "sqrt": 1, "exp": 1,
    "log": 1, "sin": 1, "cos": 1, "abs": 1, "dt": 1,
}
MAX_LENGTH = 1000
MAX_DEPTH = 30
MAX_NODES = 300
MAX_EXPONENT = 8
MAX_NESTED_POWER = 64
MAX_NUMBER = 1e30


def standard_forms():
    """Load a fresh copy of the standard form catalogue."""
    return json.loads(files(__package__).joinpath("standard_forms.json").read_text(encoding="utf-8"))


def _require(condition, message):
    if not condition:
        raise ValueError(message)


def _exponent(node):
    negative = isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub)
    literal = node.operand if negative else node
    _require(
        isinstance(literal, ast.Constant)
        and type(literal.value) in (int, float)
        and abs(literal.value) <= MAX_EXPONENT,
        "exponent must be a small numeric literal",
    )
    return -literal.value if negative else literal.value


def parse(expression):
    """Return the syntax tree after checking every node and resource limit."""
    _require(isinstance(expression, str) and 0 < len(expression) <= MAX_LENGTH,
             "expression missing or too long")
    nesting = 0
    for char in expression:
        nesting += (char in "([") - (char in ")]")
        _require(0 <= nesting <= MAX_DEPTH, "invalid bracket nesting")
    # Python comments and explicit line continuations are outside the language.
    _require("#" not in expression and "\\" not in expression, "unexpected character")
    try:
        tree = ast.parse(expression, mode="eval")
    except (SyntaxError, RecursionError, MemoryError) as exc:
        raise ValueError("invalid expression") from exc

    pending = [(tree.body, 1, 1)]
    count = 0
    while pending:
        node, depth, power = pending.pop()
        count += 1
        _require(depth <= MAX_DEPTH and count <= MAX_NODES, "expression too deep or too large")
        children = ()
        if isinstance(node, ast.Constant):
            _require(type(node.value) in (int, float) and abs(node.value) <= MAX_NUMBER,
                     "number not allowed")
        elif isinstance(node, ast.Name):
            _require(node.id not in FUNCTIONS, f"function without arguments: {node.id}")
        elif isinstance(node, ast.Call):
            _require(isinstance(node.func, ast.Name) and node.func.id in FUNCTIONS,
                     "unknown function")
            name = node.func.id
            _require(not node.keywords and len(node.args) == FUNCTIONS[name],
                     f"invalid arguments to {name}")
            children = node.args
            if name == "identity":
                size = children[0]
                _require(isinstance(size, ast.Constant) and type(size.value) is int
                         and size.value == 3, "identity(3) only")
        elif isinstance(node, ast.Subscript):
            index = node.slice
            _require(isinstance(index, ast.Constant) and type(index.value) is int
                     and 0 <= index.value <= 2, "component must be 0, 1 or 2")
            children = (node.value,)
        elif isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub):
            children = (node.operand,)
        elif isinstance(node, ast.BinOp):
            if isinstance(node.op, ast.Pow):
                power *= max(1, abs(_exponent(node.right)))
                _require(power <= MAX_NESTED_POWER, "nested powers too large")
            else:
                _require(isinstance(node.op, (ast.Add, ast.Sub, ast.Mult, ast.Div)),
                         "operator not allowed")
                if isinstance(node.op, ast.Div):
                    denominator = node.right
                    if isinstance(denominator, ast.UnaryOp) and isinstance(denominator.op, ast.USub):
                        denominator = denominator.operand
                    _require(not isinstance(denominator, ast.Constant) or denominator.value != 0,
                             "division by zero")
            children = (node.left, node.right)
        else:
            raise ValueError(f"syntax not allowed: {type(node).__name__}")
        pending.extend((child, depth + 1, power) for child in children)
    return tree


def names(expression):
    """Return the variable names used by a valid expression."""
    return {node.id for node in ast.walk(parse(expression))
            if isinstance(node, ast.Name) and node.id not in FUNCTIONS}


def value(expression, env, functions, times, number=float):
    """Evaluate a parsed expression using caller-supplied values and operations."""
    def evaluate(node):
        if isinstance(node, ast.Constant):
            return number(node.value)
        if isinstance(node, ast.Name):
            _require(node.id in env, f"no value for {node.id}")
            return env[node.id]
        if isinstance(node, ast.Subscript):
            return evaluate(node.value)[node.slice.value]
        if isinstance(node, ast.UnaryOp):
            return times(number(-1), evaluate(node.operand))
        if isinstance(node, ast.Call):
            name = node.func.id
            _require(name in functions, f"function unavailable: {name}")
            arguments = [3] if name == "identity" else [evaluate(arg) for arg in node.args]
            return functions[name](*arguments)
        left = evaluate(node.left)
        if isinstance(node.op, ast.Pow):
            return left ** _exponent(node.right)
        right = evaluate(node.right)
        if isinstance(node.op, ast.Add):
            return left + right
        if isinstance(node.op, ast.Sub):
            return left + times(number(-1), right)
        if isinstance(node.op, ast.Mult):
            return times(left, right)
        return times(left, number(1) / right)

    tree = parse(expression)
    try:
        return evaluate(tree.body)
    except (ArithmeticError, TypeError, IndexError) as exc:
        raise ValueError(f"incompatible shapes or numbers: {expression[:80]}") from exc
