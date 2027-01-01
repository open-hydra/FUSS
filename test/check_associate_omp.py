#!/usr/bin/env python3
"""Static check: no associate name crosses an OpenMP construct in the Fortran sources.

An associate name is the name an ASSOCIATE, SELECT TYPE or SELECT RANK statement gives its selector. Two uses are
violations: (1) a name associated outside an OpenMP construct of the same procedure and referenced inside it; (2) an
ASSOCIATE, SELECT TYPE or SELECT RANK statement inside an OpenMP construct. Such code conforms (OpenMP 5.2, section
5.1.1: an associate name of a variable is shared if its association occurs outside of the construct, and otherwise
has the data-sharing attribute of its selector) and gfortran compiles it right. ifx with OpenMP does not, in the
shapes tried on small programs: with 2023.1 and with 2024.1.0 a name of (1) designates an undefined object inside a
`do` construct, with or without `collapse`, and inside a `single` construct, when the construct is orphaned (not
inside a `parallel` construct of the same procedure); of (2), 2023.1 gives wrong values or stops, on four threads,
with an ASSOCIATE in the body of a worksharing loop, and 2024.1.0 with an ASSOCIATE inside a `parallel` construct
whose name a `do collapse(3)` there uses. Which shapes that compiler gets right turns on details (the collapse
depth, the bounds of the loops), so every construct is refused alike: name the object in full inside the construct,
or hand it to a procedure called there.

Constructs followed: those a directive opens with one or more of the words parallel, do, simd, sections, workshare,
single, master, masked, critical, task, taskloop, taskgroup, target, teams, distribute, loop, scope. With do, simd,
taskloop, loop or distribute among them the construct is the loop nest after the directive, else it runs to its
`end` directive; the clauses of the directive that opens a construct belong to it. Free-form source only (a
fixed-form file under DIR is an error). A scanner, not a parser: statements are split at `;`, continuations joined,
comments and the contents of character literals dropped, preprocessor lines skipped (so both branches of a
conditional are read), `!$ ` lines read as code; a keyword argument that carries the name (`f(name = x)`) and a
component of that name (`x%name`) are not references.

Usage: python3 -I check_associate_omp.py [--selftest] DIR [DIR ...]
Runs its self-test (planted violations and clean forms, each with the violations it must give), then scans every
Fortran file under each DIR: one line per violation. Exit 0 clean, 1 on a violation, 2 when the self-test fails, the
scanner loses track of a file's blocks, a fixed-form file is met, a DIR is not a folder, or no file is found.
`--selftest` alone prints one line per case."""
import io, os, re, sys, tempfile

FORTRAN = ('.f90', '.F90', '.f95', '.F95', '.f03', '.F03', '.f08', '.F08')
FIXED = ('.f', '.F', '.for', '.FOR', '.f77', '.F77', '.ftn', '.FTN')
WORDS = ('taskgroup', 'workshare', 'distribute', 'taskloop', 'sections', 'critical', 'parallel', 'target', 'single',
         'master', 'masked', 'teams', 'scope', 'task', 'simd', 'loop', 'end', 'do')          # longest first
LOOP_WORDS = ('do', 'simd', 'taskloop', 'loop', 'distribute')
DIRECTIVE = re.compile(r'^\s*!\$omp\b(.*)$', re.I)
SENTINEL = re.compile(r'^(\s*)!\$(?=[\s&])')
PROC = re.compile(r'^(?:.*\s)?(?:subroutine|function)\s+(\w+)')
END_PROC = re.compile(r'^end\s*(?:subroutine|function|program)\b|^end$')
DO = re.compile(r'^(?:\w+\s*:\s*)?do(?:\s|$)(?!\s*=)')
END_DO = re.compile(r'^end\s*do\b')
ASSOC = re.compile(r'^(?:\w+\s*:\s*)?associate\s*\((.*)\)\s*$')
END_ASSOC = re.compile(r'^end\s*associate\b')
SELECT = re.compile(r'^(?:\w+\s*:\s*)?select\s*(type|rank|case)\s*\(\s*(?:(\w+)\s*=>)?\s*(\w+)?')
END_SELECT = re.compile(r'^end\s*select\b')


def clean(line, quote):
    """The code of a physical line: comment dropped, contents of character literals dropped (the quotes stay);
    `quote` is the delimiter of a literal still open from the line before, returned open or None."""
    out = []
    for ch in line:
        if quote:
            if ch == quote:
                quote = None
                out.append(ch)
        elif ch in '\'"':
            quote = ch
            out.append(ch)
        elif ch == '!':
            break
        else:
            out.append(ch)
    return ''.join(out), quote


def statements(text):
    """(first line number, 'omp' or 'code', lower-case text) of every directive and statement of a source text."""
    lines = text.split('\n')
    plain = lambda s: SENTINEL.sub(lambda m: m.group(1) + '  ', s)
    i, n = 0, len(lines)
    while i < n:
        first = i + 1
        m = DIRECTIVE.match(lines[i])
        if m:
            d = clean(m.group(1), None)[0].rstrip()
            while d.endswith('&') and i + 1 < n and DIRECTIVE.match(lines[i + 1]):
                i += 1
                d = d[:-1] + ' ' + clean(DIRECTIVE.match(lines[i]).group(1), None)[0].strip().lstrip('&')
                d = d.rstrip()
            i += 1
            yield first, 'omp', ' '.join(d.lower().split())
            continue
        line = plain(lines[i])
        if line.lstrip().startswith('#'):
            i += 1
            continue
        code, quote = clean(line, None)
        code = code.rstrip()
        while (quote or code.endswith('&')) and i + 1 < n and not DIRECTIVE.match(lines[i + 1]):
            i += 1
            nxt = plain(lines[i])
            if not quote and nxt.lstrip().startswith('#'):
                continue
            more, quote_after = clean(nxt, quote)
            if quote:                                     # inside a literal: the line goes on where the last stopped
                code += more.rstrip() if not quote_after else ''
                quote = quote_after
                continue
            if not more.strip():                          # a comment or an empty line inside the statement
                continue
            more = more.strip()
            code = code[:-1].rstrip() + ' ' + (more[1:] if more.startswith('&') else more)
            quote = quote_after
        i += 1
        for st in code.split(';'):
            st = ' '.join(re.sub(r'\s*%\s*', '%', st).lower().split())
            if st:
                yield first, 'code', st


def directive_kind(d):
    """(is an `end` directive, the construct's words) -- no words when the directive opens no construct followed here."""
    words = []
    for tok in re.findall(r'[a-z_]+|[^a-z_\s]+', d):
        if not tok[0].isalpha():
            break
        parts, rest = [], tok
        while rest:
            w = next((w for w in WORDS if rest.startswith(w)), None)
            if w is None:
                break
            parts.append(w)
            rest = rest[len(w):]
        if rest:
            if words == ['target'] and tok in ('enter', 'exit', 'update'):
                words = []                                # target enter data, target exit data, target update
            break
        words += parts
    end = bool(words) and words[0] == 'end'
    words = tuple(w for w in (words[1:] if end else words) if w != 'end')
    return end, words


def associate_names(inner):
    """The names before `=>` in an ASSOCIATE statement's list."""
    items, depth, start = [], 0, 0
    for k, ch in enumerate(inner):
        if ch in '([':
            depth += 1
        elif ch in ')]':
            depth -= 1
        elif ch == ',' and depth == 0:
            items.append(inner[start:k])
            start = k + 1
    items.append(inner[start:])
    return [m.group(1) for m in (re.match(r'\s*(\w+)\s*=>', it) for it in items) if m]


def referenced(name, st):
    """True when statement `st` references `name`: not as a component, not as the keyword of an argument."""
    for m in re.finditer(r'(?<![%\w])' + re.escape(name) + r'\b', st):
        before, after = st[:m.start()].rstrip(), st[m.end():].lstrip()
        keyword = before.endswith(('(', ',')) and after.startswith('=') and not after.startswith(('==', '=>'))
        if not keyword:
            return True
    return False


def scan(text, path):
    """(violations, scanner errors, number of constructs, number of associations) of one source text; a violation is
    (path, line, procedure, 'use' or 'inside', name, message)."""
    hits, errors = [], []
    proc = '?'
    names = []          # association stack: [kind, line, [names]]
    selects = []        # select stack: True for select type / rank, False for select case
    constructs = []     # open OpenMP constructs: dict(words, line, loop, depth, outside, seen)
    dodepth, nconstructs, nassoc = 0, 0, 0

    def lost(line, what):
        errors.append('%s:%d: [%s] the scanner lost track: %s' % (path, line, proc, what))

    def use(which, line, st):
        for c in which:
            for n, aline in c['outside']:
                if n not in c['seen'] and referenced(n, st):
                    c['seen'].add(n)
                    hits.append((path, line, proc, 'use', n,
                                 "associate name '%s' (line %d) is referenced inside the OpenMP '%s' construct of line %d"
                                 % (n, aline, ' '.join(c['words']), c['line'])))

    for line, kind, st in statements(text):
        if kind == 'omp':
            end, words = directive_kind(st)
            if not words:
                continue
            loop = any(w in LOOP_WORDS for w in words)
            if end:
                if loop:
                    continue                              # closed where its loop nest ended
                if constructs and not constructs[-1]['loop'] and constructs[-1]['words'] == words:
                    constructs.pop()
                else:
                    lost(line, '`end %s` closes no open construct' % ' '.join(words))
                continue
            nconstructs += 1
            constructs.append(dict(words=words, line=line, loop=loop, depth=None, seen=set(),
                                   outside=[(n, a[1]) for a in names for n in a[2]]))
            use(constructs[-1:], line, st)                # the clauses of its own directive
            continue
        # a Fortran statement: references first, then the blocks it opens or closes
        use(constructs, line, st)
        if END_PROC.match(st):
            if constructs:
                lost(line, 'the OpenMP construct of line %d is open at the end of the procedure' % constructs[-1]['line'])
            if names:
                lost(line, 'the association of line %d is open at the end of the procedure' % names[-1][1])
            constructs, names, selects, proc = [], [], [], '?'
            continue
        m = PROC.match(st)
        if m and not st.startswith('end'):
            proc = m.group(1)
            continue
        if DO.match(st):
            dodepth += 1
            for c in constructs:
                if c['loop'] and c['depth'] is None:
                    c['depth'] = dodepth
            continue
        if END_DO.match(st):
            while constructs and constructs[-1]['loop'] and constructs[-1]['depth'] == dodepth:
                constructs.pop()
            dodepth -= 1
            continue
        m = ASSOC.match(st)
        if m:
            new = associate_names(m.group(1))
            nassoc += 1
            names.append(['associate', line, new])
        m2 = None if m else SELECT.match(st)
        if m2:
            typed = m2.group(1) != 'case'
            selects.append(typed)
            if typed:
                new = [n for n in (m2.group(2) or m2.group(3),) if n]
                nassoc += 1
                names.append(['select ' + m2.group(1), line, new])
        if (m or (m2 and selects[-1])) and constructs:
            c = constructs[-1]
            what = names[-1][0].upper()
            hits.append((path, line, proc, 'inside', ','.join(new),
                         "%s (names: %s) inside the OpenMP '%s' construct of line %d"
                         % (what, ', '.join(new) or 'none', ' '.join(c['words']), c['line'])))
        if m or m2:
            continue
        if END_ASSOC.match(st):
            if names and names[-1][0] == 'associate':
                names.pop()
            else:
                lost(line, '`end associate` closes no open ASSOCIATE')
            continue
        if END_SELECT.match(st):
            if not selects:
                lost(line, '`end select` closes no open SELECT')
            elif selects.pop():
                if names and names[-1][0].startswith('select'):
                    names.pop()
                else:
                    lost(line, '`end select` closes no open SELECT TYPE')
    if constructs:
        lost(len(text.split('\n')), 'the OpenMP construct of line %d is open at the end of the file' % constructs[-1]['line'])
    if names:
        lost(len(text.split('\n')), 'the association of line %d is open at the end of the file' % names[-1][1])
    return hits, errors, nconstructs, nassoc


# ----------------------------------------------------------------------------------------------------------------
# Self-test: (case, source, the violations it must give as 'use:<name>' / 'inside:<names>', scanner errors expected)
HEAD = "subroutine s ( d )\n  integer :: b, i, j, k\n"
TAIL = "end subroutine s\n"
CASES = [
    ('orphaned do collapse(3), the name passed to a procedure',
     HEAD + "  associate ( blk => d%blk(b) )\n  !$omp do collapse(3) schedule(static) private(i,j,k)\n"
     "  do k = 1, 2\n  do j = 1, 2\n  do i = 1, 2\n    call inner ( blk, i, j, k )\n  enddo ; enddo ; enddo\n"
     "  !$omp end do\n  end associate\n" + TAIL, ['use:blk'], 0),
    ('orphaned single',
     HEAD + "  associate ( blk => d%blk(b) )\n  !$omp single\n  blk%x = 0\n  !$omp end single\n  end associate\n" + TAIL,
     ['use:blk'], 0),
    ('the only reference in a select case statement',
     HEAD + "  associate ( blk => d%blk(b) )\n  !$omp do\n  do i = 1, 2\n    select case ( blk%kind )\n"
     "    case default\n      j = i\n    end select\n  enddo\n  !$omp end do\n  end associate\n" + TAIL, ['use:blk'], 0),
    ('the only reference in the bounds of the loop',
     HEAD + "  associate ( blk => d%blk(b) )\n  !$omp do\n  do i = 1, blk%n\n    j = i\n  enddo\n  !$omp end do\n"
     "  end associate\n" + TAIL, ['use:blk'], 0),
    ('a second name after a comment line inside the continued statement',
     HEAD + "  associate ( one => d%one, &   ! the first\n              ! a comment line\n"
     "              & two => d%blk(b) )\n  !$omp do\n  do i = 1, 2\n    two%x(i) = 0\n  enddo\n  end associate\n" + TAIL,
     ['use:two'], 0),
    ('combined parallel do, written without the blank',
     HEAD + "  associate ( blk => d%blk(b) )\n  !$omp paralleldo private(i)\n  do i = 1, 2\n    blk%x(i) = 0\n  enddo\n"
     "  !$omp endparalleldo\n  end associate\n" + TAIL, ['use:blk'], 0),
    ('a reference on a conditional-compilation line',
     HEAD + "  associate ( blk => d%blk(b) )\n  !$omp parallel\n  !$ j = blk%n\n  !$omp end parallel\n  end associate\n" + TAIL,
     ['use:blk'], 0),
    ('select type with its own name, used in a critical construct',
     HEAD + "  select type ( p => d%obj )\n  type is ( t )\n  !$omp critical (c)\n  p%x = 1\n  !$omp end critical (c)\n"
     "  end select\n" + TAIL, ['use:p'], 0),
    ('select type on the selector itself',
     HEAD + "  select type ( d )\n  class is ( t )\n  !$omp master\n  d%x = 1\n  !$omp end master\n  end select\n" + TAIL,
     ['use:d'], 0),
    ('ASSOCIATE inside a loop construct',
     HEAD + "  !$omp do\n  do i = 1, 2\n    associate ( y => d%blk(i) )\n    y%x = 0\n    end associate\n  enddo\n"
     "  !$omp end do\n" + TAIL, ['inside:y'], 0),
    ('two names, two constructs: each pair once',
     HEAD + "  associate ( a => d%a, c => d%c )\n  !$omp do\n  do i = 1, 2\n    a%x = c%x\n    a%y = 0\n  enddo\n"
     "  !$omp single\n  c%x = 0\n  !$omp end single\n  end associate\n" + TAIL, ['use:a', 'use:c', 'use:c'], 0),
    ('a reference after an inner loop, still inside the construct',
     HEAD + "  associate ( blk => d%blk(b) )\n  !$omp do\n  do j = 1, 2\n    do i = 1, 2\n      k = i\n    enddo\n"
     "    blk%x(j) = 0\n  enddo\n  !$omp end do\n  end associate\n" + TAIL, ['use:blk'], 0),
    ('ASSOCIATE inside a parallel construct, used in a loop construct inside it',
     HEAD + "  !$omp parallel\n  associate ( blk => d%blk(b) )\n  !$omp do\n  do i = 1, 2\n    blk%x(i) = 0\n  enddo\n"
     "  !$omp end do\n  end associate\n  !$omp end parallel\n" + TAIL, ['inside:blk', 'use:blk'], 0),
    ('the only reference in a clause of the directive',
     HEAD + "  associate ( blk => d%blk(b) )\n  !$omp do schedule(static, blk%chunk)\n  do i = 1, 2\n    j = i\n  enddo\n"
     "  !$omp end do\n  end associate\n" + TAIL, ['use:blk'], 0),
    ('clean: the object named in full',
     HEAD + "  !$omp do collapse(3) schedule(static) private(i,j,k)\n  do k = 1, 2\n  do j = 1, 2\n  do i = 1, 2\n"
     "    call inner ( d%blk(b), i, j, k )\n  enddo ; enddo ; enddo\n  !$omp end do\n" + TAIL, [], 0),
    ('clean: a component, a comment, a literal and a keyword argument of that name',
     HEAD + "  associate ( blk => d%blk(b) )\n  !$omp do\n  do i = 1, 2\n    d % blk(b)%x = 0   ! blk\n"
     "    print *, 'blk', \"blk\"\n    call f ( i, blk = j )\n  enddo\n  !$omp end do\n  end associate\n" + TAIL, [], 0),
    ('clean: the construct after the end of the association, and an association with no construct',
     HEAD + "  associate ( blk => d%blk(b) )\n  blk%x = 0\n  end associate\n  !$omp do\n  do i = 1, 2\n    blk = i\n"
     "  enddo\n  !$omp end do\n" + TAIL, [], 0),
    ('clean: directives that open no construct',
     HEAD + "  associate ( blk => d%blk(b) )\n  !$omp barrier\n  blk%x = 0\n  !$omp atomic\n  blk%n = blk%n + 1\n"
     "  !$omp taskwait\n  end associate\n  !$omp sections\n  !$omp section\n  i = 1\n  !$omp end sections\n" + TAIL, [], 0),
    ('clean: a target directive that opens no construct',
     HEAD + "  !$omp target update to ( d )\n  i = 1\n  !$omp target enter data map ( to: d )\n" + TAIL, [], 0),
    ('lost track: a construct without its end',
     HEAD + "  !$omp single\n  i = 1\n" + TAIL, [], 1),
]


def walk(roots):
    """(violations, errors, files read, constructs, associations) over every Fortran file under the folders `roots`."""
    hits, errors, nfiles, ncons, nassoc = [], [], 0, 0, 0
    for root in roots:
        if not os.path.isdir(root):
            errors.append('%s: not a folder' % root)
            continue
        for folder, _, files in sorted(os.walk(root)):
            for f in sorted(files):
                path = os.path.join(folder, f)
                if f.endswith(FIXED):
                    errors.append('%s: fixed-form source is not read by this check' % path)
                if f.endswith(FORTRAN):
                    with io.open(path, encoding='utf-8', errors='replace') as src:
                        h, e, c, a = scan(src.read(), path)
                    hits += h
                    errors += e
                    nfiles += 1
                    ncons += c
                    nassoc += a
    return hits, errors, nfiles, ncons, nassoc


def verdict(hits, errors, nfiles):
    """The exit code: 2 on an error (the scanner's, or a folder that is not there) or when no file was read, else 1 on a
    violation, else 0."""
    return 2 if errors or nfiles == 0 else 1 if hits else 0


# Folders for the self-test of walk and verdict: (case, {file name: source}, a second folder to scan that does not
# exist or None, the exit code they must give)
SOURCE = dict((case[0], case[1]) for case in CASES)
CLEAN = SOURCE['clean: the object named in full']
PLANTED = SOURCE['orphaned do collapse(3), the name passed to a procedure']
LOST = SOURCE['lost track: a construct without its end']
FOLDERS = [
    ('a folder with a clean file', {'a.f90': CLEAN, 'notes.txt': PLANTED}, None, 0),
    ('a folder with a violation in a subfolder', {'a.f90': CLEAN, os.path.join('sub', 'b.F90'): PLANTED}, None, 1),
    ('a folder with a fixed-form file', {'a.f90': CLEAN, 'old.f': CLEAN}, None, 2),
    ('a folder with no Fortran file', {'notes.txt': PLANTED}, None, 2),
    ('a scanner error beside a violation', {'a.f90': PLANTED, 'b.f90': LOST}, None, 2),
    ('a clean folder beside a folder that does not exist', {'a.f90': CLEAN}, 'absent', 2),
]


def selftest(verbose):
    bad = 0
    for name, src, want, want_errors in CASES:
        hits, errors, _, _ = scan(src, 'selftest')
        got = sorted('%s:%s' % (h[3], h[4]) for h in hits)
        ok = got == sorted(want) and len(errors) == want_errors
        bad += not ok
        if verbose or not ok:
            print('selftest %s: %s (violations %s, wanted %s; scanner errors %d, wanted %d)'
                  % ('PASS' if ok else 'FAIL', name, got, sorted(want), len(errors), want_errors))
    for name, files, absent, want in FOLDERS:
        with tempfile.TemporaryDirectory() as top:
            for rel, src in files.items():
                path = os.path.join(top, rel)
                if not os.path.isdir(os.path.dirname(path)):
                    os.makedirs(os.path.dirname(path))
                with io.open(path, 'w', encoding='utf-8') as out:
                    out.write(src)
            got = verdict(*walk([top] + ([os.path.join(top, absent)] if absent else []))[:3])
        bad += got != want
        if verbose or got != want:
            print('selftest %s: %s (exit code %d, wanted %d)' % ('PASS' if got == want else 'FAIL', name, got, want))
    total = len(CASES) + len(FOLDERS)
    print('selftest: %d of %d cases as expected' % (total - bad, total))
    return bad == 0


def main(argv):
    only = argv[:1] == ['--selftest']
    roots = argv[1:] if only else argv
    if not selftest(only and not roots):
        return 2
    if only and not roots:
        return 0
    if not roots:
        print(__doc__)
        return 2
    hits, errors, nfiles, ncons, nassoc = walk(roots)
    for h in hits:
        print('%s:%d: [%s] %s' % (h[0], h[1], h[2], h[5]))
    for e in errors:
        print(e)
    print('check_associate_omp: %d files, %d OpenMP constructs, %d associations, %d violation(s), %d error(s)'
          % (nfiles, ncons, nassoc, len(hits), len(errors)))
    if nfiles == 0:
        print('check_associate_omp: no Fortran file under %s' % ' '.join(roots))
    return verdict(hits, errors, nfiles)


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
