"""
scope_check.py: finds C# locals that clash with a local or parameter of an enclosing scope (CS0136) or of the same
scope (CS0128), which no tool here can compile to find. A heuristic statement parser over Pygments' C# tokens: it knows
blocks, for/foreach/using/fixed/catch headers, if/else/while/do/switch/try, lambdas (their own scope: C# 8+ lets them
shadow), local declarations (`T a = ..., b = ...;`, `var x`, `out var x`) and method parameters.

  python3 scope_check.py FILE_OR_FOLDER...      (prints each clash; exit status 1 if any)
"""
import os, sys
from pygments.lexers import CSharpLexer
from pygments.token import Comment, Keyword, Name, Punctuation, Operator, Text, String, Number, Literal

TYPE_KEYWORDS = {"var", "int", "uint", "long", "ulong", "short", "ushort", "byte", "sbyte", "float", "double", "decimal",
                 "bool", "char", "string", "object", "dynamic"}
STATEMENT_KEYWORDS = {"return", "throw", "yield", "goto", "break", "continue", "new", "await", "case", "default", "else"}
TYPE_DECL = {"class", "struct", "interface", "enum", "namespace", "record"}


def tokens(src):
    """(kind, text, line) for each token, comments and whitespace dropped; operator characters that touch in the source
    are joined into one operator (older Pygments gives "=>" as "=" and ">")."""
    raw = []
    for pos, ttype, value in CSharpLexer().get_tokens_unprocessed(src):
        if ttype in Comment or (ttype in Text and not value.strip()):
            continue
        line = src.count("\n", 0, pos) + 1
        v = value.strip()
        if not v:
            continue
        if ttype in String or ttype in Number or ttype in Literal:
            raw.append(["lit", "<lit>", line, pos, pos + len(value)])
        elif ttype in Punctuation or ttype in Operator:
            off = pos + (len(value) - len(value.lstrip()))
            for ch in v:
                raw.append(["op", ch, line, off, off + 1]); off += 1
        else:
            raw.append(["word", v, line, pos, pos + len(value)])
    out = []
    for tok in raw:
        if out and tok[0] == "op" and out[-1][0] == "op" and out[-1][4] == tok[3] and (out[-1][1] + tok[1]) in MULTI_OPS:
            out[-1][1] += tok[1]; out[-1][4] = tok[4]
        else:
            out.append(tok)
    return [(k, v, l) for k, v, l, _, _ in out]


MULTI_OPS = {"=>", "==", "!=", "<=", ">=", "&&", "||", "++", "--", "+=", "-=", "*=", "/=", "%=", "&=", "|=", "^=", "??", "?.",
             "::", "<<", "<<=", "??="}


class Scope:
    def __init__(self, parent, root=False):
        self.parent, self.names, self.root = parent, {}, root
        self.children = []
        if parent: parent.children.append(self)


class Checker:
    def __init__(self, toks, path):
        self.t, self.i, self.path, self.problems = toks, 0, path, []

    # ---------------------------------------------------------------- helpers
    def peek(self, k=0):
        j = self.i + k
        return self.t[j] if j < len(self.t) else ("eof", "", 0)

    def val(self, k=0):
        return self.peek(k)[1]

    def next(self):
        tok = self.peek(); self.i += 1; return tok

    def declare(self, scope, name, line):
        scope.names.setdefault(name, []).append(line)

    def skip_group(self):
        """At an opening ( [ {: skip to after its match."""
        pairs = {"(": ")", "[": "]", "{": "}"}
        stack = [pairs[self.next()[1]]]
        while stack and self.i < len(self.t):
            v = self.next()[1]
            if v in pairs: stack.append(pairs[v])
            elif v == stack[-1]: stack.pop()

    # ---------------------------------------------------------------- the file
    def run(self):
        self.type_level(None)
        return self.problems

    def type_level(self, until_close):
        """Inside a namespace or type: members. A '{' after a parameter list (or an accessor) is a code body."""
        buf = []
        while self.i < len(self.t):
            kind, v, line = self.peek()
            if v == "}":
                self.next(); return
            if kind == "word" and v in TYPE_DECL:
                # skip to the type's '{' (or ';' for a file-scoped namespace)
                while self.i < len(self.t) and self.val() not in ("{", ";"):
                    self.next()
                if self.next()[1] == "{": self.type_level(True)
                buf = []
                continue
            if v == "{":
                if buf and buf[-1][1] == "=" or (buf and buf[-1][1] in ("]",) and any(b[1] == "new" for b in buf)):
                    self.skip_group(); continue                       # an initializer: new[] { ... } / = { ... }
                root = Scope(None, root=True)
                for name, l in parameters(buf):
                    self.declare(root, name, l)
                self.next()
                self.block_body(root)
                self.check(root)
                buf = []
                continue
            if v == "=>":
                # an expression-bodied member: its lambdas may have blocks
                self.next()
                root = Scope(None, root=True)
                for name, l in parameters(buf):
                    self.declare(root, name, l)
                self.expression_statement(root, [";"])
                self.check(root)
                buf = []
                continue
            if v == ";":
                self.next(); buf = []; continue
            if v in ("(", "["):
                start = self.i; self.skip_group(); buf.extend(self.t[start:self.i]); continue
            buf.append(self.next())

    # ---------------------------------------------------------------- statements
    def block_body(self, scope):
        """After '{': statements until the matching '}'."""
        while self.i < len(self.t) and self.val() != "}":
            self.statement(scope)
        self.next()

    def statement(self, scope):
        kind, v, line = self.peek()
        if v == "{":
            self.next(); self.block_body(Scope(scope)); return
        if v == ";":
            self.next(); return
        if kind == "word":
            if v in ("for", "foreach", "using", "fixed") and self.val(1) == "(":
                self.next(); inner = Scope(scope)
                self.next()                                            # (
                self.header(inner, v)
                self.statement(inner)
                return
            if v == "catch":
                self.next(); inner = Scope(scope)
                if self.val() == "(":
                    self.next(); self.header(inner, "catch")
                if self.val() == "when" and self.val(1) == "(":
                    self.next(); self.expression_group(inner)
                self.statement(inner)
                return
            if v in ("if", "while", "lock", "switch") and self.val(1) == "(":
                self.next(); self.expression_group(scope)
                if v == "switch":
                    self.next(); self.switch_body(Scope(scope))
                    return
                self.statement(scope if False else scope)
                if v == "if" and self.val() == "else":
                    self.next(); self.statement(scope)
                return
            if v == "do":
                self.next(); self.statement(scope)
                if self.val() == "while":
                    self.next(); self.expression_group(scope)
                if self.val() == ";": self.next()
                return
            if v in ("try", "finally", "checked", "unchecked", "unsafe", "else") and self.val(1) == "{":
                self.next(); self.statement(scope); return
            if v in ("case",):
                while self.i < len(self.t) and self.val() != ":":
                    self.next()
                self.next(); return
            if v == "default" and self.val(1) == ":":
                self.next(); self.next(); return
        self.expression_statement(scope, [";"], declare=True)

    def switch_body(self, scope):
        while self.i < len(self.t) and self.val() != "}":
            self.statement(scope)
        self.next()

    def header(self, scope, kind):
        """After '(' of for/foreach/using/fixed/catch: its declarations go into the loop's scope."""
        if kind in ("for", "using", "fixed"):
            self.expression_statement(scope, [";", ")"], declare=True, depth_stop=True)
            if kind == "for":
                # condition; iterator )
                while self.i < len(self.t) and self.val() != ")":
                    if self.val() == "(": self.expression_group(scope)
                    elif self.val() == "[": self.skip_group()
                    elif self.val() == "=>": self.next(); self.lambda_body()
                    else: self.next()
                self.next()
            return
        # foreach (T name in ...) / catch (T name)
        toks = []
        depth = 0
        while self.i < len(self.t):
            tok = self.peek()
            if tok[1] == "(": depth += 1
            if tok[1] == ")":
                if depth == 0: break
                depth -= 1
            if depth == 0 and tok[1] == "in" and kind == "foreach":
                break
            toks.append(self.next())
        names = [x for x in toks if x[0] == "word"]
        if names and len(names) >= 2 and names[-1][1] not in TYPE_KEYWORDS:
            self.declare(scope, names[-1][1], names[-1][2])
        if self.val() == "in":
            self.next()
            self.expression_until_close(scope)
        self.next()                                                    # )

    def expression_until_close(self, scope):
        depth = 0
        while self.i < len(self.t):
            v = self.val()
            if v == "(":
                depth += 1
            elif v == ")":
                if depth == 0: return
                depth -= 1
            elif v == "=>":
                self.next(); self.lambda_body(); continue
            self.next()

    def expression_group(self, scope):
        """At '(': an expression in parentheses (out var declarations go into scope)."""
        self.next(); depth = 1
        while self.i < len(self.t) and depth:
            kind, v, line = self.peek()
            if v == "(": depth += 1
            elif v == ")": depth -= 1
            elif v == "out" and self.out_declaration():
                d = self.out_declaration(); self.declare(scope, d[1], d[2])
            elif v == "=>":
                self.next(); self.lambda_body(); continue
            self.next()

    def out_declaration(self):
        """At 'out': the name of an `out T name` that declares a local (not a lambda's own parameter), or None."""
        if not (self.val(1) in TYPE_KEYWORDS | {"var"} and self.peek(2)[0] == "word"):
            return None
        depth, j = 0, self.i + 3
        while j < len(self.t):
            v = self.t[j][1]
            if v in ("(", "[", "{"): depth += 1
            elif v in (")", "]", "}"):
                if depth == 0:
                    return None if v == ")" and j + 1 < len(self.t) and self.t[j + 1][1] == "=>" else self.peek(2)
                depth -= 1
            elif v in (";",) and depth == 0:
                break
            j += 1
        return self.peek(2)

    def lambda_body(self):
        """After '=>': a block is its own root scope (lambdas may shadow); an expression is skipped by the caller."""
        if self.val() == "{":
            root = Scope(None, root=True)
            self.next(); self.block_body(root); self.check(root)

    def expression_statement(self, scope, stops, declare=False, depth_stop=False):
        """Tokens to a stop at depth 0; a leading local declaration declares its names; lambdas' blocks are scopes."""
        start = self.i
        toks = []
        depth = 0
        while self.i < len(self.t):
            kind, v, line = self.peek()
            if depth == 0 and v in stops:
                break
            if v == "=>":
                self.next(); toks.append(("op", "=>", line))
                if self.val() == "{":
                    self.lambda_body()
                    toks.append(("lit", "<lambda>", line))
                continue
            if v in ("(", "[", "{"): depth += 1
            elif v in (")", "]", "}"):
                if depth == 0: break
                depth -= 1
            if v == "out" and self.out_declaration():
                d = self.out_declaration(); self.declare(scope, d[1], d[2])
            toks.append(self.next())
        if self.i < len(self.t) and self.val() in stops:
            self.next()
        if declare:
            for name, l in declarators(toks):
                self.declare(scope, name, l)

    # ---------------------------------------------------------------- clashes
    def check(self, root):
        def walk(s, enclosing):
            for name, lines in s.names.items():
                if len(lines) > 1:
                    self.problems.append("%s:%d: '%s' declared twice in one scope (lines %s)" % (self.path, lines[1], name, lines))
                for outer in enclosing:
                    if name in outer.names:
                        self.problems.append("%s:%d: '%s' clashes with the enclosing scope's '%s' (line %d)" % (
                            self.path, lines[0], name, name, outer.names[name][0]))
            for c in s.children:
                walk(c, enclosing + [s])
        walk(root, [])


def parameters(buf):
    """The parameter names of a member's header (the last parenthesised group before '{' or '=>', ignoring base(...) calls)."""
    groups, depth, cur = [], 0, None
    for tok in buf:
        if tok[1] == "(":
            depth += 1
            if depth == 1: cur = []; continue
        if tok[1] == ")":
            depth -= 1
            if depth == 0: groups.append(cur); cur = None; continue
        if depth >= 1 and cur is not None: cur.append(tok)
    if not groups: return []
    # a constructor's ": base(...)" / ": this(...)" comes after its parameters
    g = groups[0] if len(groups) > 1 and any(t[1] in ("base", "this") for t in buf) else groups[-1]
    names, part, depth = [], [], 0
    for tok in g + [("op", ",", 0)]:
        if tok[1] in ("(", "[", "<"): depth += 1
        if tok[1] in (")", "]", ">"): depth -= 1
        if tok[1] == "," and depth == 0:
            eq = [k for k, t in enumerate(part) if t[1] == "="]
            p = part[:eq[0]] if eq else part
            words = [t for t in p if t[0] == "word" and t[1] not in ("ref", "out", "in", "params", "this")]
            if len(words) >= 2: names.append((words[-1][1], words[-1][2]))
            part = []
        else:
            part.append(tok)
    return names


def declarators(toks):
    """`T a = ..., b = ...` at the start of a statement: the names (T: var, a keyword type, or a dotted/generic/array name)."""
    if not toks: return []
    k = 0
    while k < len(toks) and toks[k][1] in ("const", "ref", "readonly", "static", "scoped"):
        k += 1
    if k >= len(toks) or toks[k][0] != "word" or toks[k][1] in STATEMENT_KEYWORDS: return []
    # the type
    k += 1
    while k < len(toks):
        v = toks[k][1]
        if v == "." and k + 1 < len(toks) and toks[k + 1][0] == "word":
            k += 2; continue
        if v == "<":
            d = 0
            while k < len(toks):
                if toks[k][1] == "<": d += 1
                elif toks[k][1] == ">": d -= 1
                k += 1
                if d == 0: break
            continue
        if v == "[" and k + 1 < len(toks) and toks[k + 1][1] in ("]", ","):
            while k < len(toks) and toks[k][1] != "]": k += 1
            k += 1; continue
        if v in ("?", "*"):
            k += 1; continue
        break
    if k >= len(toks) or toks[k][0] != "word": return []
    if k + 1 < len(toks) and toks[k + 1][1] not in ("=", ",") and k + 1 != len(toks):
        return []
    names = [(toks[k][1], toks[k][2])]
    depth = 0
    for j in range(k + 1, len(toks)):
        v = toks[j][1]
        if v in ("(", "[", "{"): depth += 1
        elif v in (")", "]", "}"): depth -= 1
        elif v == "," and depth == 0 and j + 1 < len(toks) and toks[j + 1][0] == "word" and (j + 2 >= len(toks) or toks[j + 2][1] in ("=", ",")):
            names.append((toks[j + 1][1], toks[j + 1][2]))
    return names


def main(paths):
    files = []
    for p in paths:
        if os.path.isdir(p):
            for d, _, fs in os.walk(p):
                files += [os.path.join(d, f) for f in fs if f.endswith(".cs")]
        else:
            files.append(p)
    problems = []
    for f in sorted(files):
        try:
            problems += Checker(tokens(open(f, encoding="utf-8-sig").read()), f).run()
        except Exception as e:
            problems.append("%s: the checker failed (%s: %s)" % (f, type(e).__name__, e))
    for p in problems: print(p)
    print("%d files, %d problems" % (len(files), len(problems)))
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
