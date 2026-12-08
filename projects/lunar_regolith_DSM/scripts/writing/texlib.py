"""Shared LaTeX helpers for the writing checks (scripts/writing/).

Deterministic and stdlib only. The checks read the body of a LaTeX document:
from \\begin{document} (or the start, for a section file) to \\label{endofbody},
or to the bibliography, whichever comes first. Comments are removed first.

prose(body) strips what is not prose: math, \\cite, \\ref, \\label, \\Fact,
\\Lit, \\includegraphics, environment markers and the column spec of tabular.
Each function keeps line breaks so that reports can give line numbers.
"""
import re

COMMENT = re.compile(r"(?<!\\)%.*")
DOC_BEGIN = re.compile(r"\\begin\{document\}")
BODY_END = re.compile(r"\\label\{endofbody\}|\\bibliography\{|\\begin\{thebibliography\}|\\end\{document\}")
MATH_ENVS = ("equation", "equation*", "align", "align*", "gather", "gather*", "multline", "multline*",
             "eqnarray", "eqnarray*", "displaymath", "math")
CITE = re.compile(r"\\cite[pt]?\*?(?:\[[^\]]*\])?\{([^}]*)\}")
FACT = re.compile(r"\\Fact\{([^}]*)\}")
PARA_TAG = re.compile(r"%\s*para:\s*([A-Za-z0-9_.\-]+)")


def _blank(m):
    """Replace a match with spaces, keeping its newlines (line numbers stay right)."""
    return re.sub(r"[^\n]", " ", m.group(0))


def strip_comments(tex):
    return "\n".join(COMMENT.sub("", line) for line in tex.split("\n"))


def body(tex):
    """The checked part of the document, comments removed, with line positions kept."""
    t = strip_comments(tex)
    m = DOC_BEGIN.search(t)
    start = m.end() if m else 0
    e = BODY_END.search(t, start)
    end = e.start() if e else len(t)
    return "\n" * t[:start].count("\n") + t[start:end]


def blank_math(t):
    for env in MATH_ENVS:
        e = re.escape(env)
        t = re.sub(r"\\begin\{" + e + r"\}.*?\\end\{" + e + r"\}", _blank, t, flags=re.S)
    t = re.sub(r"\\\[.*?\\\]", _blank, t, flags=re.S)
    t = re.sub(r"\\\(.*?\\\)", _blank, t, flags=re.S)
    t = re.sub(r"\$\$.*?\$\$", _blank, t, flags=re.S)
    t = re.sub(r"(?<!\\)\$.*?(?<!\\)\$", _blank, t, flags=re.S)
    return t


EVIDENCE_TOKEN = "zzevidencezz"


def mark_evidence(t, token=EVIDENCE_TOKEN):
    """Replace math, \\cite, \\Fact, \\Lit and \\ref with a token (newlines kept), so a sentence can be tested
    for whether it carries evidence after the markup is gone."""
    def tok(m):
        return " " + token + " " + "\n" * m.group(0).count("\n")
    for env in MATH_ENVS:
        e = re.escape(env)
        t = re.sub(r"\\begin\{" + e + r"\}.*?\\end\{" + e + r"\}", tok, t, flags=re.S)
    for rx in (r"\\\[.*?\\\]", r"\\\(.*?\\\)", r"\$\$.*?\$\$", r"(?<!\\)\$.*?(?<!\\)\$"):
        t = re.sub(rx, tok, t, flags=re.S)
    t = CITE.sub(tok, t)
    t = FACT.sub(tok, t)
    t = re.sub(r"\\Lit\{[^}]*\}", tok, t)
    t = re.sub(r"\\(?:eq|auto|page|c|C)?ref\{[^}]*\}", tok, t)
    return t


def _balanced(t, i):
    """Index just past the brace group that opens at t[i] == '{' (nested braces allowed)."""
    depth = 0
    for j in range(i, len(t)):
        depth += {"{": 1, "}": -1}.get(t[j], 0)
        if depth == 0:
            return j + 1
    return len(t)


def _blank_tabular_specs(t):
    """Blank \\begin{tabular}{spec}, \\begin{tabular*}{width}{spec} and \\begin{tabularx}{width}{spec}, nested braces
    included (p{0.2\\columnwidth})."""
    out, pos = [], 0
    for m in re.finditer(r"\\begin\{(tabular\*?|tabularx)\}", t):
        if m.start() < pos:
            continue
        j = m.end()
        groups = 2 if m.group(1) in ("tabular*", "tabularx") else 1
        for _ in range(groups):
            while j < len(t) and t[j] in " \n":
                j += 1
            if j < len(t) and t[j] == "{":
                j = _balanced(t, j)
        out.append(t[pos:m.start()])
        out.append(re.sub(r"[^\n]", " ", t[m.start():j]))
        pos = j
    out.append(t[pos:])
    return "".join(out)


def prose(t):
    """Body text with non-prose blanked out (math, references, macros that carry checked values)."""
    t = blank_math(t)
    t = CITE.sub(_blank, t)
    t = FACT.sub(_blank, t)
    t = re.sub(r"\\Lit\{[^}]*\}", _blank, t)
    t = re.sub(r"\\(?:eq|auto|page|c|C)?ref\{[^}]*\}", _blank, t)
    t = re.sub(r"\\(?:label|url|href|input|include|includegraphics|bibliographystyle)(?:\[[^\]]*\])?\{[^}]*\}",
               _blank, t)
    t = _blank_tabular_specs(t)
    t = re.sub(r"\\(?:begin|end)\{[^}]*\}(?:\[[^\]]*\])?", _blank, t)
    t = re.sub(r"\\(?:vspace|hspace|setlength|addtolength|resizebox)\*?(?:\{[^}]*\}){1,2}", _blank, t)
    t = re.sub(r"\[(?:width|height|scale|angle|trim)=[^\]]*\]", _blank, t)
    t = re.sub(r"\\(?:multicolumn|multirow)\{\d+\}", _blank, t)
    t = re.sub(r"\\[a-zA-Z]+\*?\[[^\]]*\]", _blank, t)      # optional args of other macros, e.g. \section[short]
    return t


def plain(t):
    """Prose with LaTeX markup dropped: macro names removed, braces removed, ~ and \\\\ as spaces."""
    t = re.sub(r"\\(?:textbf|textit|emph|texttt|textrm|textsc|mbox|section|subsection|subsubsection|"
               r"paragraph|caption|title|author|footnote|thanks)\*?", " ", t)
    t = re.sub(r"\\[a-zA-Z]+\*?", " ", t)
    t = t.replace("~", " ").replace("\\\\", " ").replace("{", " ").replace("}", " ").replace("&", " ")
    t = re.sub(r"\\[%$&#_{}]", " ", t)
    return t


def sentences(text):
    """(line, sentence) pairs from plain text. A sentence ends at . ! or ? followed by space and a capital."""
    out = []
    protected = re.sub(r"\b(Eqs?|Figs?|Sec|Secs|Ref|Refs|Tab|e\.g|i\.e|al|cf|vs|approx|resp|Dr|Mr|Ms|No)\.",
                       lambda m: m.group(0)[:-1] + "\u2024", text)
    # paragraphs are separated by blank lines; sentences never cross them
    pos = 0
    for para in re.split(r"(\n\s*\n)", protected):
        if not para.strip() or re.fullmatch(r"\n\s*\n", para):
            pos += len(para)
            continue
        for m in re.finditer(r"[^.!?]+(?:[.!?]+|$)", para):
            s = " ".join(m.group(0).split()).replace("\u2024", ".")
            if len(s.split()) >= 3:
                line = protected[:pos + m.start() + (len(m.group(0)) - len(m.group(0).lstrip()))].count("\n") + 1
                out.append((line, s))
        pos += len(para)
    return out


def cites(t):
    """(line, key) for every key of every \\cite in t."""
    out = []
    for m in CITE.finditer(t):
        line = t[:m.start()].count("\n") + 1
        out += [(line, k.strip()) for k in m.group(1).split(",") if k.strip()]
    return out


def facts_used(t):
    return [(t[:m.start()].count("\n") + 1, m.group(1).strip()) for m in FACT.finditer(t)]


def paragraphs(tex):
    """{tag: text} for paragraphs tagged with a '% para: <id>' comment on the line before them.

    The text runs from the tag to the next tag, a blank line or a sectioning command. Comments are kept out.
    """
    out = {}
    lines = tex.split("\n")
    i = 0
    while i < len(lines):
        m = PARA_TAG.search(lines[i])
        if not m:
            i += 1
            continue
        tag, buf, i = m.group(1), [], i + 1
        while i < len(lines) and lines[i].strip() and not PARA_TAG.search(lines[i]) \
                and not re.match(r"\s*\\(?:sub)*section", lines[i]):
            buf.append(COMMENT.sub("", lines[i]))
            i += 1
        out[tag] = "\n".join(buf)
    return out


def prose_words(tex):
    """Words of prose in a section, floats (table, figure) and comments excluded: the count a length limit means."""
    t = strip_comments(tex)
    t = re.sub(r"\\begin\{(table\*?|figure\*?)\}.*?\\end\{\1\}", " ", t, flags=re.S)
    return len(re.findall(r"[A-Za-z]+", plain(prose(mark_evidence(t, "")))))
