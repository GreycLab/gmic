# Best Practices for Coding G'MIC Filters

## General Rules
1. Use English for all filter names, parameters, variables, and comments.
2. Indent using 2 spaces per level.
3. Keep all lines under 120 characters (including indentation); wrap long lines with `\`.
4. To test code execution against a recent G'MIC version, use the Python binding (`pip install gmic`).

## Command Pipeline
5. Whitespace separates pipeline items. Never put spaces in argument lists or variable assignments (`var=3`, not `var = 3`). Enclose arguments containing spaces (e.g., strings) in double quotes.
6. Variable substitutions (`$var`, `${var}`) and math evaluations (`{expr}`) are **not** expanded inside double-quoted strings (only command arguments such as `$1`, `$2`, `$*` are). Leave `$var` and `{expr}` unquoted and concatenate them with quoted literal fragments instead (e.g., `echo $nb_iter" iterations"`, not `echo "$nb_iter iterations"`). Prefer `$var` by default, and use braces `${var}` **only** when the character immediately following the variable name—including right after an adjacent `"` or `\` continuation—is a letter, digit, or `_` that could be absorbed into the variable name (e.g., `${_net_forward}"I(x,0,0) = ..."` or `${_nn_lib}\` followed by `"encode_in..."`, whereas `$nb_iter" iterations"` and `$p1$p2` need no braces). Moreover, if `$var` contains spaces, leaving it unquoted (e.g., `echo $var`) will **not** split the pipeline item: spaces inside `$var` are automatically preserved within that single argument. Use `{_expr}` (leading underscore) to format floating-point values concisely in text/logs (e.g., `{_pi}` → `3.14159`).
7. Use `foreach { ... }` to process each image individually instead of `repeat $! l[$>] ... done done`.
8. Prefix a command with `+` to append its output as a new image (`+mirror[0] x`). Clone an existing image using `[n]` (index or name); the `dup` command does not exist.
9. Multi-image selections (`[a,b]`) are always sorted by increasing image index and deduplicated. Never assume `my_cmd[a,b]` will expose `[0]=a` and `[1]=b` inside `my_cmd` unless `a` is guaranteed to have a lower index than `b`. Prefer passing a single image `[a]` (passing any secondary index/name as an argument, or creating small helper buffers such as LUTs inside the command).
10. Do not wrap Boolean expressions in `{}` inside control statements (`if round(x)>=pi`, not `if {round(x)>=pi}`).
11. Use `var:=expr` instead of `var={expr}` for computed assignments (e.g., `x:=round(pi)`).
12. `endl` is deprecated and removed; use `done` or `}` instead.
13. Prefer command shortcuts (`r` = `resize`, `f` = `fill`, `c` = `cut`, `n` = `normalize`, `s` = `split`, `t` = `text`, `j` = `image`, `a` = `append`, `e` = `echo`, `w` = `window`, etc.) and standalone selection shortcuts (`.` = `[-1]`, `..` = `[-2]`, `...` = `[-3]`). Never use `.` inside brackets `[...]` (write `a[img,-1]`, not `a[img,.]`).
14. Create and fill a new image in one step with `width,height,depth,spectrum,"expr"` instead of `width,height,depth,spectrum f. "expr"`. Similarly, to evaluate a side-effect math expression over a grid (e.g., a mini-batch), prefer `width,height,depth,spectrum,:$expr rm.` (prefixing with `:` for parallel execution) over creating an image followed by `eval.`.

## Mathematical Expressions
15. Double-quoted math expressions (e.g., in `fill`, `eval`) may span multiple lines for readability. Follow these spacing rules:
    - **Add spaces** around `=`, `+`, `-`, and after commas in control-flow functions (`for ()`, `while ()`, `do ()`, `if ()`, `repeat()`, `fill()`, `expr()`).
    - **Omit spaces** around `*`, `/`, `==`, `>=`, `<=`, `>`, `<`, `%`, `?`, `:`, and after commas in regular function calls (`f(x,y,z)`).
    - **Omit spaces before parentheses** when calling a function (`f(x,y)`, not `f (x,y)`), except for control-flow functions (`for ()`, `while ()`, `do ()`, `repeat ()` and `if ()`).
    - Example: `z = (x*y + 5)%8` (not `z = (x * y + 5) % 8`).
16. Use `%` instead of `/100` (`x%`, not `x/100`), and `°` instead of `*pi/180` (`angle°`, not `angle*pi/180`).
17. `mod()` and `clamp()` do not exist; use `%` (`x%y`) and `cut(value,min,max)` instead.
18. Prefer `cond?expr_if:expr_else;` to `if(cond,expr_if,expr_else);` and `cond?expr_if;` to `if(cond,expr_if)` if `expr_if` and `expr_else` are short enough.
19. When `eval` runs on a multi-channel image (`spectrum > 1`), an expression returning a scalar is evaluated **once per channel (`c`)**, whereas an expression returning a vector (e.g., ending with `I` or `I(x,y,z) = ...`) is evaluated **once per pixel `(x,y,z)`**. To mutate a multi-channel pixel in place during `eval`, write `I(x,0,0) = ...` (or `I(x,y,z) = ...`); assigning `I = ...` only modifies a local variable.
20. When scattering or binning values from one image into another (e.g., histograms), use `eval` **without an image selection** and an explicit loop (`eval "for (k = 0, k<w#0, ++k, ...)"`) to guarantee sequential, single-pass, race-free accumulation.
21. Pre-assemble composite math expressions outside tight loops (e.g., `train_expr=$p1$p2`), and avoid defining ad-hoc math macros (`f(x) = [...]`) right after large concatenated library strings across `\` continuations; prefer inline assignments (`IN = [...];`).

## Neural Networks (`nn_lib`)
22. Store mini-batch samples along `z` (`1,1,$batch_size,1,:$train_expr rm.`). Because `nn_*_backward` accumulates into thread-local `d#layer` vectors with `+=`, explicitly reset `dIN*=0;` and `d${net}_${layer}*=0;` for all non-loss, non-trainer layers between `${_${net}_backward}` and `${_${net}_update}` whenever `batch_size` can exceed the thread count.
23. Pre-compile the full training-step math expression once before the training loop by concatenating `$_nn_lib`, the input/target expression, `${_${net}_training}`, `${_${net}_forward}`, `${_${net}_loss}`, `${_${net}_backward}`, `$reset_d`, and `${_${net}_update}`.
24. For forward-only inference (e.g., evaluation or ODE sampling loops), include only `$_nn_lib`, the input setup (`IN = [...]`), and `${_${net}_forward}`, then read `${net}_${out_layer}` (never invoke loss, backward, or update code).
25. For unbounded signed regression outputs (e.g., velocity fields or coordinates), end with a linear `nn_fc` (no `nn_nl`, optionally using residual He initialization `4`). Read training metrics directly from the trainer image `${net}_${trainer_name}` (`i[1]` = current LR, `i[2]` = current loss, `i[8]` = short-term loss, `i[20]` = long-term loss).

## G'MIC-Qt GUI & Filter Parameters
26. Prefix the main filter command with `fx_`. If a custom preview command is needed, use the same name suffixed with `_preview`.
27. Start the `#@gui` parameter definition with these exact three lines:
~~~
#@gui : Description = note{"<span color="#EE5500"><b>Description:</b></span> \
# A one-line description of what the filter does. Keep it short and concise.
#@gui : "}, sep = separator()
~~~
28. End the `#@gui` parameter definition with these exact two lines, setting `YYYY/MM/DD` to today's date and keeping **exactly 6 non-breaking spaces** before `Latest Update:`:
~~~
#@gui : sep = separator()
#@gui : note = note("<small>Author: <i>Author Name</i>.      Latest Update: <i>YYYY/MM/DD</i>.</small>")
~~~
29. Format parameter names in APA Title Case. Append ` (%)`, ` (px)`, or ` (deg.)` to parameters representing percentages, pixels, or degrees.
30. Omit the leading `0` in `choice()` when the first item is the default.
31. Prefix randomizable parameter types with `~` (e.g., `Color = ~color(255,255,255)`).
32. Include a `Random Seed` parameter only if the preview closely matches the final rendered output.
33. Group related parameters (e.g., "Colors", "Geometry") between two `separator()` entries, with a group header note right after the first separator:
~~~
#@gui : note = note("<small><span color="#CC3300"><b>Colors:</b></span></small>")
~~~
34. Do not specify default argument values in `fx_*` commands (e.g., avoid `${1=10}`); G'MIC-Qt always passes all parameter values.
35. If a filter has more than 6 parameters, unpack them into named variables at the start of the command instead of referencing `$1`, `$2`, etc.:
~~~
seed,randomize,nbd,dsz,imode,istr,flo,swi,det,palsel,r1,g1,b1,r2,g2,b2,pr,pg,pb=${1-19}
~~~