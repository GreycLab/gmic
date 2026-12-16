# Best Practices for Coding G'MIC Filters

## General Rules
1. Use English for all filter names, parameters, variables, and comments.
2. Indent using 2 spaces per level.
3. Keep all lines under 120 characters (including indentation); wrap long lines with `\`.
4. To test code execution against a recent G'MIC version, use the Python binding (`pip install gmic`).

## Command Pipeline
5. Whitespace separates pipeline items. Never put spaces in argument lists or variable assignments (`var=3`, not `var = 3`). Enclose arguments containing spaces (e.g., strings) in double quotes.
6. Variable substitutions (`$var`, `${var}`) and math evaluations (`{expr}`) are **not** expanded inside double-quoted strings (only command arguments such as `$1`, `$2`, `$*` are). Leave `$var` and `{expr}` unquoted and concatenate them with quoted literal fragments instead (e.g., `echo $nb_iter" iterations"`, not `echo "$nb_iter iterations"`). Moreover, if `$var` contains spaces, leaving it unquoted (e.g., `echo $var`) will **not** split the pipeline item: spaces inside `$var` are automatically preserved within that single argument.
7. Use `foreach { ... }` to process each image individually instead of `repeat $! l[$>] ... done done`.
8. Prefix a command with `+` to append its output as a new image (`+mirror[0] x`). Clone an existing image using `[n]` (index or name); the `dup` command does not exist.
9. Do not wrap Boolean expressions in `{}` inside control statements (`if round(x)>=pi`, not `if {round(x)>=pi}`).
10. Use `var:=expr` instead of `var={expr}` for computed assignments (e.g., `x:=round(pi)`).
11. `endl` is deprecated and removed; use `done` or `}` instead.
12. Prefer command shortcuts (`r` = `resize`, `f` = `fill`, `c` = `cut`, `n` = `normalize`, `s` = `split`, etc.) and selection shortcuts (`.` = `[-1]`, `..` = `[-2]`, `...` = `[-3]`).
13. Create and fill a new image in one step with `width,height,depth,spectrum,"expr"` instead of `width,height,depth,spectrum f. "expr"`.

## Mathematical Expressions
14. Double-quoted math expressions (e.g., in `fill`, `eval`) may span multiple lines for readability. Follow these spacing rules:
    - **Add spaces** around `=`, `+`, `-`, and after commas in control-flow functions (`for ()`, `while ()`, `do ()`, `if ()`, `repeat()`, `fill()`, `expr()`).
    - **Omit spaces** around `*`, `/`, `==`, `>=`, `<=`, `>`, `<`, `%`, `?`, `:`, and after commas in regular function calls (`f(x,y,z)`).
    - **Omit spaces before parentheses** when calling a function (`f(x,y)`, not `f (x,y)`), except for control-flow functions (`for ()`, `while ()`, `do ()`, `repeat ()` and `if ()`).
    - Example: `z = (x*y + 5)%8` (not `z = (x * y + 5) % 8`).
15. Use `%` instead of `/100` (`x%`, not `x/100`), and `°` instead of `*pi/180` (`angle°`, not `angle*pi/180`).
16. `mod()` and `clamp()` do not exist; use `%` (`x%y`) and `cut(value,min,max)` instead.
17. Prefer `cond?expr_if:expr_else;` to `if(cond,expr_if,expr_else);` and `cond?expr_if;` to `if(cond,expr_if)` if `expr_if` and `expr_else` are short enough.

## G'MIC-Qt GUI & Filter Parameters
18. Prefix the main filter command with `fx_`. If a custom preview command is needed, use the same name suffixed with `_preview`.
19. Start the `#@gui` parameter definition with these exact three lines:
~~~
#@gui : Description = note{"<span color="#EE5500"><b>Description:</b></span> \
# A one-line description of what the filter does. Keep it short and concise.
#@gui : "}, sep = separator()
~~~
20. End the `#@gui` parameter definition with these exact two lines, setting `YYYY/MM/DD` to today's date and keeping **exactly 6 non-breaking spaces** before `Latest Update:`:
~~~
#@gui : sep = separator()
#@gui : note = note("<small>Author: <i>Author Name</i>.      Latest Update: <i>YYYY/MM/DD</i>.</small>")
~~~
21. Format parameter names in APA Title Case. Append ` (%)`, ` (px)`, or ` (deg.)` to parameters representing percentages, pixels, or degrees.
22. Omit the leading `0` in `choice()` when the first item is the default.
23. Prefix randomizable parameter types with `~` (e.g., `Color = ~color(255,255,255)`).
24. Include a `Random Seed` parameter only if the preview closely matches the final rendered output.
25. Group related parameters (e.g., "Colors", "Geometry") between two `separator()` entries, with a group header note right after the first separator:
~~~
#@gui : note = note("<small><span color="#CC3300"><b>Colors:</b></span></small>")
~~~
26. Do not specify default argument values in `fx_*` commands (e.g., avoid `${1=10}`); G'MIC-Qt always passes all parameter values.
27. If a filter has more than 6 parameters, unpack them into named variables at the start of the command instead of referencing `$1`, `$2`, etc.:
~~~
seed,randomize,nbd,dsz,imode,istr,flo,swi,det,palsel,r1,g1,b1,r2,g2,b2,pr,pg,pb=${1-19}
~~~