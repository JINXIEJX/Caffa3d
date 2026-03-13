#!/usr/bin/env python3
"""
convert_f77_to_f95.py
---------------------
Converts CAFFA3D Fortran 77 fixed-format source files (.f) to
Fortran 95 free-format (.f90) and replaces all INCLUDE / COMMON
declarations with a single  USE caffa3d_module  statement.

Usage:
    python3 convert_f77_to_f95.py
"""

import re
import os
import textwrap

# ---------------------------------------------------------------
# The include files that are replaced by the module
# ---------------------------------------------------------------
MODULE_INCLUDES = {
    'param3d.inc', 'partype3d.inc', 'parinw3d.inc',
    'indexc3d.inc', 'logic3d.inc', 'bound3d.inc', 'bcinw3d.inc',
    'rcont3d.inc', 'var3d.inc', 'geo3d.inc', 'varold3d.inc',
    'charac3d.inc', 'model3d.inc', 'grad3d.inc', 'gradold3d.inc',
    'coef3d.inc', 'propcell3d.inc',
    # new1.f has some old 2-D includes; keep those as-is (not present anyway)
}

# ---------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------

def is_comment_line(line: str) -> bool:
    """True for Fortran-77 comment lines (C or * in column 1)."""
    if not line:
        return False
    return line[0].upper() in ('C', '*') and (len(line) == 1 or line[1] in (' ', '\t', '\n', '\r') or True)

def is_continuation(line: str) -> bool:
    """True when column 6 (index 5) is a continuation character."""
    if len(line) < 6:
        return False
    col6 = line[5]
    return col6 not in (' ', '0', '\n', '\r', '')

def strip_fixed(line: str) -> str:
    """Return the code portion of a fixed-format line (cols 7-72)."""
    # Remove trailing newline/spaces first
    raw = line.rstrip('\n\r')
    # The label field is cols 1-5 (indices 0-4), continuation col 6 (index 5)
    # Code starts at col 7 (index 6)
    code = raw[6:] if len(raw) > 6 else ''
    return code

def fix_comment(text: str) -> str:
    """Convert inline ! already present or just return as-is."""
    return text

def convert_comment_line(line: str) -> str:
    """Convert a Fortran-77 comment line to free-format."""
    raw = line.rstrip('\n\r')
    # Replace leading C or * with !
    if raw and raw[0].upper() in ('C', '*'):
        rest = raw[1:]
        # Blank comment line
        if not rest.strip():
            return '!'
        return '!' + rest
    return raw

def get_label(line: str) -> str:
    """Return statement label (cols 1-5), stripped."""
    return line[:5].strip() if len(line) >= 5 else ''

def detect_program_unit_name(lines):
    """
    Scan the raw fixed-format lines and build a mapping from
    line-index -> (unit_type, unit_name) for PROGRAM / SUBROUTINE /
    FUNCTION statements.  Used later to emit 'END unit_type name'.
    """
    units = []   # list of (line_idx, type_str, name_str)
    for i, line in enumerate(lines):
        raw = line.rstrip('\n\r').upper()
        # skip comment and continuation
        if is_comment_line(line):
            continue
        if is_continuation(line):
            continue
        code = strip_fixed(line).strip()
        # PROGRAM name
        m = re.match(r'^PROGRAM\s+(\w+)', code)
        if m:
            units.append((i, 'PROGRAM', m.group(1)))
            continue
        # SUBROUTINE name(...)
        m = re.match(r'^SUBROUTINE\s+(\w+)', code)
        if m:
            units.append((i, 'SUBROUTINE', m.group(1)))
            continue
        # type FUNCTION name(...)
        m = re.match(r'(?:\w+\s+)*FUNCTION\s+(\w+)', code)
        if m:
            units.append((i, 'FUNCTION', m.group(1)))
            continue
    return units

def join_continuation_lines(raw_lines):
    """
    Merge fixed-format continuation lines into single logical lines.
    Returns list of (label, code_text, original_line_range).
    label is the statement label string (may be empty).
    """
    logical = []   # (label, text)
    i = 0
    while i < len(raw_lines):
        line = raw_lines[i]
        stripped = line.rstrip('\n\r')

        # Pure comment line – keep as-is, not joined
        if is_comment_line(line):
            logical.append(('COMMENT', stripped))
            i += 1
            continue

        # Blank line
        if not stripped.strip():
            logical.append(('BLANK', ''))
            i += 1
            continue

        # Regular or labelled line
        label = get_label(line)
        code = strip_fixed(line)

        # Accumulate continuation lines
        j = i + 1
        while j < len(raw_lines):
            nxt = raw_lines[j]
            nxt_stripped = nxt.rstrip('\n\r')
            if is_comment_line(nxt):
                # embedded comment inside continuation block – attach separately
                break
            if is_continuation(nxt):
                code += ' ' + strip_fixed(nxt).strip()
                j += 1
            else:
                break

        logical.append((label, code))
        i = j

    return logical

def include_name(code: str):
    """
    If code is an INCLUDE statement, return the bare filename (lowercase).
    Otherwise return None.
    """
    m = re.match(r"^\s*INCLUDE\s+'([^']+)'", code, re.IGNORECASE)
    if m:
        return os.path.basename(m.group(1)).lower()
    m = re.match(r'^\s*INCLUDE\s+"([^"]+)"', code, re.IGNORECASE)
    if m:
        return os.path.basename(m.group(1)).lower()
    return None

def is_common_block(code: str) -> bool:
    return bool(re.match(r'^\s*COMMON\s*/\w+/', code, re.IGNORECASE))

def indent_code(code: str) -> str:
    """Add 2-space base indent if code is not a preprocessor / label."""
    return '  ' + code.rstrip()

def wrap_long_line(line: str, max_len=100) -> list:
    """
    If a free-format code line exceeds max_len characters, split it
    using & continuation markers.  Returns a list of lines.
    """
    if len(line) <= max_len:
        return [line]

    # Don't wrap comment lines
    stripped = line.lstrip()
    if stripped.startswith('!'):
        return [line]

    # Simple split strategy: find last comma before max_len-6
    indent = len(line) - len(stripped)
    ind_str = ' ' * indent
    result = []
    remainder = line.rstrip()
    while len(remainder) > max_len:
        # Try to break at last comma within limit
        chunk = remainder[:max_len - 4]
        pos = chunk.rfind(',')
        if pos < 0:
            # No comma – break at operator or just truncate
            pos = max(max_len - 4, len(ind_str) + 1)
        result.append(remainder[:pos + 1] + '  &')
        remainder = ind_str + '    ' + remainder[pos + 1:].lstrip()
    result.append(remainder)
    return result

# ---------------------------------------------------------------
# Main conversion function
# ---------------------------------------------------------------

def convert_file(src_path: str, dst_path: str):
    """Convert a single .f file to a .f90 file."""

    with open(src_path, 'r', errors='replace') as f:
        raw_lines = f.readlines()

    # Detect program unit structure for END statement rewriting
    units = detect_program_unit_name(raw_lines)
    # Build a set of line indices that start program units
    unit_map = {idx: (kind, name) for (idx, kind, name) in units}

    # Join continuation lines into logical lines
    logical = join_continuation_lines(raw_lines)

    # ---- Build the output ----
    out_lines = []
    use_added = False     # Have we emitted 'USE caffa3d_module' for current unit?
    in_unit = False
    current_unit = ('', '')
    unit_stack = list(units)  # consume from front as we encounter unit starts

    # We need to track line index to know when we enter a new unit
    # Re-scan raw_lines to map logical lines back... simpler: just track by PROGRAM/SUBROUTINE/FUNCTION tokens
    # We'll use a simpler approach: scan logical lines in order.

    # Track whether we've already inserted USE for each unit
    unit_use_done = False

    i_unit = 0  # index into unit_stack

    for kind, code in logical:

        # ---- Comment line ----
        if kind == 'COMMENT':
            out_lines.append(convert_comment_line(code))
            continue

        # ---- Blank line ----
        if kind == 'BLANK':
            out_lines.append('')
            continue

        label = kind   # kind is actually the label here (may be '' or a number)
        code_stripped = code.strip()
        code_upper = code_stripped.upper()

        # ---- Detect start of a new program unit ----
        is_prog_start = False
        m_prog = re.match(r'^(PROGRAM|SUBROUTINE)\s+(\w+)', code_upper)
        m_func = re.match(r'(?:\w+\s+)*FUNCTION\s+(\w+)', code_upper)
        if m_prog or m_func:
            is_prog_start = True
            unit_use_done = False
            use_added = False

        # ---- Handle INCLUDE statements ----
        inc = include_name(code_stripped)
        if inc is not None:
            if inc.lower() in MODULE_INCLUDES:
                # Replace with USE caffa3d_module (only once per unit)
                if not use_added:
                    if label:
                        out_lines.append(f'{label}  USE caffa3d_module')
                    else:
                        out_lines.append('  USE caffa3d_module')
                    use_added = True
                # Skip all subsequent module-include lines
                continue
            else:
                # Keep non-module includes as-is (e.g., old 2-D includes in new1.f)
                prefix = f'{label}  ' if label else '  '
                out_lines.append(prefix + code_stripped)
                continue

        # ---- Drop COMMON block declarations (now in module) ----
        if is_common_block(code_stripped):
            continue

        # ---- Rewrite bare END to END SUBROUTINE / END PROGRAM etc. ----
        if re.match(r'^END\s*$', code_upper):
            # Find the current unit type/name by scanning what we've seen
            # Use the units list: track which unit we are currently in
            # We'll track with a simple counter that advances when we emit program unit starts
            if i_unit < len(unit_stack):
                _, uk, un = unit_stack[i_unit]
                out_lines.append(f'END {uk} {un}')
                i_unit += 1
            else:
                out_lines.append('END')
            unit_use_done = False
            use_added = False
            continue

        # ---- Reconstruct the output line ----
        # Prefix label if present
        if label:
            prefix = label.ljust(5) + ' '
        else:
            prefix = '  '

        out_line = prefix + code_stripped
        final_lines = wrap_long_line(out_line)
        out_lines.extend(final_lines)

        # After a program unit header, emit USE then IMPLICIT NONE
        # (Fortran 95 requires USE before IMPLICIT NONE)
        if is_prog_start and not unit_use_done:
            out_lines.append('  USE caffa3d_module')
            out_lines.append('  IMPLICIT NONE')
            use_added = True
            unit_use_done = True

    # Write output
    os.makedirs(os.path.dirname(dst_path), exist_ok=True)
    with open(dst_path, 'w') as f:
        f.write('\n'.join(out_lines) + '\n')
    print(f'  Converted: {os.path.basename(src_path)} -> {os.path.basename(dst_path)}')


# ---------------------------------------------------------------
# File list
# ---------------------------------------------------------------

BASE = os.path.join(os.path.dirname(__file__), 'caffa3d.MB')
OUT  = os.path.join(os.path.dirname(__file__), 'caffa3d.MB.f95')

FILES = [
    (os.path.join(BASE, 'caffa3d.MB.f'),                       os.path.join(OUT, 'caffa3d.f90')),
    (os.path.join(BASE, 'innwalls.user.f'),                    os.path.join(OUT, 'innwalls_user.f90')),
    (os.path.join(BASE, 'turbulence.models.f'),                os.path.join(OUT, 'turbulence_models.f90')),
    (os.path.join(BASE, 'user.f'),                             os.path.join(OUT, 'user.f90')),
    (os.path.join(BASE, 'new1.f'),                             os.path.join(OUT, 'new1.f90')),
    (os.path.join(BASE, 'solverSIP',         'sipsol3d.f'),    os.path.join(OUT, 'solverSIP',         'sipsol3d.f90')),
    (os.path.join(BASE, 'solverSIP.OpenMP',  'sipsol3d.f'),    os.path.join(OUT, 'solverSIP.OpenMP',  'sipsol3d.f90')),
    (os.path.join(BASE, 'solverCGSTAB',      'cgstab3d.f'),    os.path.join(OUT, 'solverCGSTAB',      'cgstab3d.f90')),
]

if __name__ == '__main__':
    print('Converting CAFFA3D sources to Fortran 95 free format...')
    for src, dst in FILES:
        if os.path.exists(src):
            convert_file(src, dst)
        else:
            print(f'  SKIPPED (not found): {src}')
    print('Done.')
