# Best Practices for Coding G'MIC Filters

## General Rules
1. Use English for all filter names, parameters, variables, and comments.
2. Indent using 2 spaces per level.
3. Keep all lines under 120 characters (including indentation); wrap long lines with `\`.
4. To test code execution against a recent G'MIC version, use the Python binding (`pip install gmic`).

## Command Pipeline
5. Whitespace separates pipeline items. Never put spaces around `=` / `:=` or unquoted inside argument lists or assignment expressions (`var=3`, not `var = 3`). Enclose any argument or right-hand-side math expression containing spaces (such as strings or `+`/`-` operators per Rule 16) in double quotes (`a,b:="50,50 - x"`, not `a,b:=50,50 - x`, which G'MIC splits into `a,b:=50,50`, `-`, and `x`).
6. Variable substitutions (`$var`, `${var}`) and math evaluations (`{expr}`) are **not** expanded inside double-quoted strings (only command arguments such as `$1`, `$2`, `$*` are). Leave `$var` and `{expr}` unquoted and concatenate them with quoted literal fragments instead (e.g., `echo $nb_iter" iterations"`, not `echo "$nb_iter iterations"`). Prefer `$var` by default, and use braces `${var}` **only** when the character immediately following the variable name—including right after an adjacent `"` or `\` continuation—is a letter, digit, or `_` that could be absorbed into the variable name (e.g., `${_net_forward}"I(x,0,0) = ..."` or `${_nn_lib}\` followed by `"encode_in..."`, whereas `$nb_iter" iterations"` and `$p1$p2` need no braces). Moreover, if `$var` contains spaces, leaving it unquoted (e.g., `echo $var`) will **not** split the pipeline item: spaces inside `$var` are automatically preserved within that single argument. Use `{_expr}` (leading underscore) to format floating-point values concisely in text/logs (e.g., `{_pi}` → `3.14159`).
7. Use `foreach { ... }` to process each image individually instead of `repeat $! l[$>] ... done done`.
8. Prefix a command with `+` to append its output as a new image (`+mirror[0] x`). Always prefer `+cmd[sel]` (e.g., `+f[img] "255 - i"`, `+my_cmd[img]`) over cloning first and running in-place (`[img] f. "255 - i"`). Conversely, clone existing images using `[sel]` alone (e.g., `[0]`, `[mblur]`); the `dup` command does not exist, and `+[sel]` is **not** a clone—standalone `+` invokes the `add` command (which sums selected images and is a no-op when `sel` contains a single image).
9. Inside a custom command, only its selected images are visible (re-indexed from `0`); caller image labels are not accessible (unless passed as an argument and fetched via `pass`). Ensure helpers designed for `+my_cmd[sel]` always leave the expected output on the stack (e.g., end with `k[0]` rather than fragile removals like `rm[0,-1]` or `rm..`).
10. Multi-image selections (`[a,b]`) are always sorted by increasing image index and deduplicated. Never assume `my_cmd[a,b]` will expose `[0]=a` and `[1]=b` inside `my_cmd` unless `a` is guaranteed to have a lower index than `b`. Prefer passing a single image `[a]` (passing any secondary index/name as an argument, or creating small helper buffers such as LUTs inside the command).
11. Do not wrap Boolean expressions in `{}` inside control statements (`if`, `elif`, `while`: `if round(x)>=pi`, not `if {round(x)>=pi}`). To keep compound conditions readable without splitting the pipeline item, enclose the spaces around `&&` and `||` in double quotes (e.g., `if w==1" && "d==1`, rather than `if w==1&&d==1`).
12. Use `var:=expr` instead of `var={expr}` for computed assignments (e.g., `x:=round(pi)`). When several variables have a closely related meaning (e.g., the dimensions of an image, the bounds of a range, the components of a color or of a vector), assign them in a single multiple assignment `a,b,c:=expr_a,expr_b,expr_c` rather than in a chain of separate assignments (e.g., `w0,h0,s0:=w,h,s` and `vmin,vmax:=im,iM`, not `w0:=w h0:=h s0:=s vmin:=im vmax:=iM`). Do not group unrelated variables just to shorten the code, and split the assignment over several lines whenever the line would exceed 120 characters. Avoid grouping variables whose expressions depend on one another within the same assignment (e.g., `a,b:=w/2,a*h`): use separate assignments in that case.
13. `endl` is deprecated and removed; use `done` or `}` instead.
14. Prefer command shortcuts (`r` = `resize`, `f` = `fill`, `c` = `cut`, `n` = `normalize`, `s` = `split`, `t` = `text`, `j` = `image`, `a` = `append`, `e` = `echo`, `w` = `window`, etc.) and standalone selection shortcuts (`.` = `[-1]`, `..` = `[-2]`, `...` = `[-3]`). Never use `.` inside brackets `[...]` (write `a[img,-1]`, not `a[img,.]`), and never pass standalone `.` or `..` as an `[image]` argument (write `*[-2,-1]` or `mul[-1] [-2]`, not `*. ..`).
15. Create and fill a new image in one step with `width,height,depth,spectrum,"expr"` instead of `width,height,depth,spectrum f. "expr"`. Similarly, to evaluate a side-effect math expression over a grid (e.g., a mini-batch), prefer `width,height,depth,spectrum,:$expr rm.` (prefixing with `:` for parallel execution) over creating an image followed by `eval.`.

## Mathematical Expressions
16. Double-quoted math expressions (e.g., in `fill`, `eval`) may span multiple lines for readability. Follow these spacing rules:
    - **Add spaces** around `=`, `+`, `-`, and after commas in control-flow functions (`for ()`, `while ()`, `do ()`, `if ()`, `repeat()`, `fill()`, `expr()`).
    - **Omit spaces** around `*`, `/`, `==`, `>=`, `<=`, `>`, `<`, `%`, `?`, `:`, and after commas in regular function calls (`f(x,y,z)`).
    - **Omit spaces before parentheses** when calling a function (`f(x,y)`, not `f (x,y)`), except for control-flow functions (`for ()`, `while ()`, `do ()`, `repeat ()` and `if ()`).
    - Example: `z = (x*y + 5)%8` (not `z = (x * y + 5) % 8`).
17. Use `%` instead of `/100` (`x%`, not `x/100`), and `°` instead of `*pi/180` (`angle°`, not `angle*pi/180`).
18. `mod()` and `clamp()` do not exist; use `%` (`x%y`) and `cut(value,min,max)` instead.
19. Prefer `cond?expr_if:expr_else;` to `if(cond,expr_if,expr_else);` and `cond?expr_if;` to `if(cond,expr_if)` if `expr_if` and `expr_else` are short enough.
20. When `eval` runs on a multi-channel image (`spectrum > 1`), an expression returning a scalar is evaluated **once per channel (`c`)**, whereas an expression returning a vector (e.g., ending with `I` or `I(x,y,z) = ...`) is evaluated **once per pixel `(x,y,z)`**. To mutate a multi-channel pixel in place during `eval`, write `I(x,0,0) = ...` (or `I(x,y,z) = ...`); assigning `I = ...` only modifies a local variable.
21. When scattering or binning values from one image into another (e.g., histograms), use `eval` **without an image selection** and an explicit loop (`eval "for (k = 0, k<w#0, ++k, ...)"`) to guarantee sequential, single-pass, race-free accumulation.
22. Pre-assemble composite math expressions outside tight loops (e.g., `train_expr=$p1$p2`), and avoid defining ad-hoc math macros (`f(x) = [...]`) right after large concatenated library strings across `\` continuations; prefer inline assignments (`IN = [...];`).

## G'MIC-Qt GUI & Filter Parameters
23. Prefix the main filter command with `fx_`. If a custom preview command is needed, use the same name suffixed with `_preview`.
24. Start the `#@gui` parameter definition with these exact three lines:
~~~
#@gui : Description = note{"<span color="#EE5500"><b>Description:</b></span> \
# A one-line description of what the filter does. Keep it short and concise.
#@gui : "}, sep = separator()
~~~
25. End the `#@gui` parameter definition with these exact two lines, setting `YYYY/MM/DD` to today's date and keeping **exactly 6 non-breaking spaces** before `Latest Update:`:
~~~
#@gui : sep = separator()
#@gui : note = note("<small>Author: <i>Author Name</i>.      Latest Update: <i>YYYY/MM/DD</i>.</small>")
~~~
26. Format parameter names in APA Title Case. Append ` (%)`, ` (px)`, or ` (deg.)` to parameters representing percentages, pixels, or degrees.
27. Omit the leading `0` in `choice()` when the first item is the default, and explicitly specify the 0-based default index (`choice{default,...}`) whenever the source preset uses a non-zero default.
28. Prefix randomizable parameter types with `~` (e.g., `Color = ~color(255,255,255)`).
29. Include a `Random Seed` parameter only if the preview closely matches the final rendered output.
30. Group related parameters (e.g., "Colors", "Geometry") between two `separator()` entries, with a group header note right after the first separator:
~~~
#@gui : note = note("<small><span color="#CC3300"><b>Colors:</b></span></small>")
~~~
31. Do not specify default argument values in `fx_*` commands (e.g., avoid `${1=10}`); G'MIC-Qt always passes all parameter values.
32. If a filter has more than 6 parameters, unpack them into named variables at the start of the command instead of referencing `$1`, `$2`, etc.:
~~~
seed,randomize,nbd,dsz,imode,istr,flo,swi,det,palsel,r1,g1,b1,r2,g2,b2,pr,pg,pb=${1-19}
~~~
