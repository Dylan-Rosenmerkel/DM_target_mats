"""Formulas that a person types, such as g_chi*g_e/(q^2 + m_med^2): read, checked for their units, and evaluated on arrays.

Only arithmetic and the functions below are understood. The text is never run as a program."""

import ast
from fractions import Fraction

import numpy as np

FUNCTIONS = {
    'sqrt': np.sqrt,
    'exp': np.exp,
    'log': np.log,
    'sin': np.sin,
    'cos': np.cos,
    'tanh': np.tanh,
    'arctan': np.arctan,
    'abs': np.abs,
}
SAME = ('abs',)  # functions that keep the units of what is inside
OPERATORS = {
    ast.Add: np.add,
    ast.Sub: np.subtract,
    ast.Mult: np.multiply,
    ast.Div: np.divide,
    ast.Pow: np.power,
}
SPELLED = {'^': '**', '²': '**2', '³': '**3', '⁴': '**4', '·': '*', '×': '*', '−': '-', '√': 'sqrt'}


class FormulaError(ValueError):
    """What is wrong with a formula, in words for the person who typed it."""


def _unit(power):
    return 'no unit' if power == 0 else 'the unit eV' + ('' if power == 1 else f'^{power}')


class Formula:
    """A formula in natural units. names: the symbols in it, in the order they appear."""

    def __init__(self, text):
        self.text = str(text or '').strip()
        plain = self.text
        for a, b in SPELLED.items():
            plain = plain.replace(a, b)
        if not plain:
            raise FormulaError('Type a formula.')
        if len(plain) > 500:
            raise FormulaError('The formula is too long.')
        try:
            self.tree = ast.parse(plain, mode='eval').body
        except (SyntaxError, ValueError) as e:
            near = plain[: getattr(e, 'offset', None) or 0][-12:]
            raise FormulaError(
                'This is not a complete formula'
                + (f', the trouble is near "{near}"' if near else '')
                + '. Write every multiplication with *, as in g*q^2.'
            ) from None
        self.names = []
        self._look(self.tree)

    def _look(self, node):
        if isinstance(node, ast.BinOp) and type(node.op) in OPERATORS:
            self._look(node.left)
            self._look(node.right)
        elif isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.USub, ast.UAdd)):
            self._look(node.operand)
        elif isinstance(node, ast.Call):
            name = getattr(node.func, 'id', None)
            if name not in FUNCTIONS:
                raise FormulaError(
                    f'{name or "This"} is not a function I know. Known are {", ".join(FUNCTIONS)}. '
                    'Write a multiplication in front of a bracket with *.'
                )
            if len(node.args) != 1 or node.keywords:
                raise FormulaError(f'{name} takes one value.')
            self._look(node.args[0])
        elif isinstance(node, ast.Name):
            if node.id in FUNCTIONS:
                raise FormulaError(f'{node.id} needs a value in brackets.')
            if node.id not in self.names:
                self.names.append(node.id)
        elif not (isinstance(node, ast.Constant) and type(node.value) in (int, float)):
            raise FormulaError('Only numbers, names, + - * / ^ and brackets can be used.')

    def __call__(self, **values):
        """The value for numbers or arrays, one for every name."""
        return self._value(values, float)

    def complex(self, **values):
        """The same for complex numbers. A tiny imaginary step gives the slope: f'(x) = Im f(x + ih) / h."""
        return self._value(values, complex)

    def _value(self, values, kind):
        missing = [n for n in self.names if n not in values]
        if missing:
            raise FormulaError(f'{", ".join(missing)} has no value.')

        def value(node):
            if isinstance(node, ast.Constant):
                return float(node.value)
            if isinstance(node, ast.Name):
                return np.asarray(values[node.id], kind)
            if isinstance(node, ast.UnaryOp):
                return -value(node.operand) if isinstance(node.op, ast.USub) else value(node.operand)
            if isinstance(node, ast.Call):
                return FUNCTIONS[node.func.id](value(node.args[0]))
            return OPERATORS[type(node.op)](value(node.left), value(node.right))

        with np.errstate(all='ignore'):
            return np.asarray(value(self.tree), kind)

    def python(self, library='np'):
        """The formula as Python code, for a script: functions come from numpy."""
        if library in self.names:
            raise FormulaError(f'{library} cannot be the name of a parameter.')

        def code(node):
            if isinstance(node, ast.Call):
                return ast.Call(
                    ast.Attribute(ast.Name(library, ast.Load()), node.func.id, ast.Load()),
                    [code(node.args[0])],
                    [],
                )
            if isinstance(node, ast.BinOp):
                return ast.BinOp(code(node.left), node.op, code(node.right))
            if isinstance(node, ast.UnaryOp):
                return ast.UnaryOp(node.op, code(node.operand))
            return node

        return ast.unparse(code(self.tree))

    def power(self, units):
        """The power of energy that the formula has, from {name: power of eV}. Fails where unlike things are added."""

        def number(node):
            """The value of an exponent, which must be a plain number."""
            try:
                x = Formula.__new__(Formula)
                x.names, x.tree = [], node
                x._look(node)
                if x.names:
                    raise FormulaError('')
                return Fraction(float(x())).limit_denominator(1000)
            except (FormulaError, OverflowError, ValueError):
                raise FormulaError('An exponent of something with a unit must be a number.') from None

        def of(node):
            if isinstance(node, ast.Constant):
                return None if node.value == 0 else Fraction(0)  # zero can have any unit
            if isinstance(node, ast.Name):
                return Fraction(units.get(node.id, 0))
            if isinstance(node, ast.UnaryOp):
                return of(node.operand)
            if isinstance(node, ast.Call):
                inside = of(node.args[0])
                if node.func.id == 'sqrt':
                    return None if inside is None else inside / 2
                if inside and node.func.id not in SAME:
                    raise FormulaError(
                        f'What stands in {node.func.id}(...) has {_unit(inside)}; it must be a pure number.'
                    )
                return inside if node.func.id in SAME else Fraction(0)
            a, b = of(node.left), of(node.right)
            if isinstance(node.op, (ast.Add, ast.Sub)):
                if a is not None and b is not None and a != b:
                    l, r = ast.unparse(node.left), ast.unparse(node.right)
                    raise FormulaError(
                        f'{l} has {_unit(a)} and {r} has {_unit(b)}: they cannot be added.'.replace('**', '^')
                    )
                return b if a is None else a
            if isinstance(node.op, ast.Pow):
                if not a:
                    if b:
                        raise FormulaError(
                            f'The exponent {ast.unparse(node.right)} has {_unit(b)}; it must be a pure number.'
                        )
                    return a
                return a * number(node.right)
            a, b = a or 0, b or 0
            return a + b if isinstance(node.op, ast.Mult) else a - b

        return of(self.tree) or Fraction(0)
