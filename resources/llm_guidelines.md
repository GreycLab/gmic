# G'MIC Coding Guidelines

## General
1. Use English for all filter names, parameters, variables, and comments (for GUI localization, see #36).
2. Indent 2 spaces/level.
3. Keep all lines <120 chars (incl. indentation); wrap long lines with `\`. When wrapping a line, move any trailing `#` comment to the line above—otherwise the wrapped remainder of the comment is executed as code.
4. Before defining a command name, verify it exists neither in the G'MIC standard library nor in other installed filters; the last definition silently overwrites earlier ones.
5. Start each file with a brief summary of the algorithm steps. Before each internal command, document its purpose, expected selection, output, and arguments (`$1 = ...`).
6. Inside long commands, comment the purpose of each block and non-obvious design choices (*why*, not *what*); avoid restating what the code already shows. Comments must never alter code behavior (verify by diffing files stripped of comments).

## Command Pipeline
7. Whitespace splits pipeline items. Never put spaces around `=`/`:=` or unquoted in arg lists/assignments (`var=3`, not `var = 3`). Double-quote any arg or RHS math expr containing spaces (strings, or `+`/`-` per #25): `a,b:="50,50 - x"`, not `a,b:=50,50 - x` (splits into `a,b:=50,50`, `-`, `x`).
8. `$var`, `${var}`, `{expr}` do **not** expand inside `""` (only cmd args `$1`, `$2`, `$*` do). Leave `$var` and `{expr}` unquoted, concatenated with quoted literals (`echo $nb_iter" iterations"`, not `echo "$nb_iter iterations"`). Unquoted `$var` preserves internal spaces as one arg (`echo $var`). Prefer `$var`; use `${var}` **only** when immediately followed—even across adjacent `"` or `\` continuation—by a letter, digit, or `_` (`${_net_forward}"I(x,0,0) = ..."`, `${_nn_lib}\` + `"encode_in..."`; no braces in `$nb_iter" iterations"`, `$p1$p2`). Use `{_expr}` for concise float formatting in text/logs (`{_pi}` → `3.14159`). Evaluate percentages before passing them to another command (`_cmd {$value%}`, not `_cmd $value%`), as arguments are substituted as text.
9. Use `foreach { ... }` instead of `repeat $! l[$>] ... done done`.
10. Prefix `+cmd[sel]` to append output as a new image (`+mirror[0] x`, `+f[img] "255 - i"`, `+my_cmd[img]`) over cloning + in-place (`[img] f. "255 - i"`). Clone via `[sel]` alone (`[0]`, `[mblur]`); `dup` does not exist, and `+[sel]` is **not** a clone (standalone `+` = `add`, summing selection; no-op on 1 image). Note that `l[sel] { ... }` modifies selected images in place; use `+l[sel] { ... }` if the originals are still needed afterwards.
11. Inside a custom cmd, only selected images are visible (re-indexed from `0`); caller labels are inaccessible unless passed as arg and fetched via `pass`. Helpers for `+my_cmd[sel]` must leave expected output on stack (end with `k[0]`, not fragile `rm[0,-1]`/`rm..`).
12. Name private helpers `_<command>_<suffix>`. Call via `_$0_<suffix>` whenever `$0` is that parent cmd (inside `fx_stamp`, write `_$0_noise`, not `_fx_stamp_noise`) so renames leave no stale calls. Use the literal name in: helper definitions (`_fx_stamp_noise :`), `*_preview` cmds, and helpers calling sibling helpers (since `$0` differs). No braces needed in `_$0_noise` (exception to #8).
13. Multi-image selections `[a,b]` are sorted by ascending index and deduplicated. Never assume `my_cmd[a,b]` exposes `[0]=a` and `[1]=b` unless `a<b` is guaranteed. Prefer passing single `[a]` (pass secondary index/name as arg, or create helper buffers like LUTs inside cmd). All commands acting on a selection—including `append` and `=> a,b`—process images in **list order**, not selection order (after `k[a,b]`, `[0]` may still be `b`). Use `mv` to reorder images explicitly before naming with `=>` or appending (e.g., `mv[alpha] $!` before `a[colors,alpha] c`).
14. Image labels (`$name`) expand to numeric indices at item-interpretation time; never insert, remove, or reorder images between constructing an expression containing `#"$name"` and evaluating it. Never give the same name to both a variable and an image.
15. Never wrap Booleans in `{}` in `if`/`elif`/`while` (`if round(x)>=pi`, not `if {round(x)>=pi}`). Keep compound conditions readable in one item by quoting spaces around `&&`/`||` (`if w==1" && "d==1`, not `if w==1&&d==1`).
16. Use `var:=expr`, not `var={expr}` (`x:=round(pi)`). Group closely related vars (image dimensions, range bounds, color/vector components) in one assignment `a,b,c:=expr_a,expr_b,expr_c` (`w0,h0,s0:=w,h,s`; `vmin,vmax:=im,iM`), not chained assignments (`w0:=w h0:=h...`). Don't group unrelated vars, wrap across lines if >120 chars, and keep interdependent expressions separate (not `a,b:=w/2,a*h`).
17. `endl` is deprecated/removed; use `done` or `}`.
18. Prefer cmd shortcuts (`r`=`resize`, `f`=`fill`, `c`=`cut`, `n`=`normalize`, `s`=`split`, `t`=`text`, `j`=`image`, `a`=`append`, `e`=`echo`, `w`=`window`, `i`=`input`, etc.) and standalone selection shortcuts (`.`=`[-1]`, `..`=`[-2]`, `...`=`[-3]`). Never use `.` inside `[...]` (`a[img,-1]`, not `a[img,.]`) or pass standalone `.`/`..` as `[image]` arg (`*[-2,-1]` or `mul[-1] [-2]`, not `*. ..`).
19. Create+fill in one step: `width,height,depth,spectrum,"expr"` instead of `width,height,depth,spectrum f. "expr"`. **Exception:** immediately after a command with optional arguments (e.g., `srgb2lab[img]`), write `i` (`input`) explicitly (`i {w},1,1,10,"..."`) so the new image spec is not consumed as an optional argument. For grid side-effects (e.g., mini-batch), prefer `width,height,depth,spectrum,:$expr rm.` (`:` = parallel execution) over creating an image + `eval.`.
20. Call `srand` at the start of **every** command that uses random numbers—not just once at the filter entry point—since intermediate commands may also draw random values. This is required for preview, flattened output, and separate layers to match.

## Image Processing & Output
21. After applying `median` to an indexed-color image, re-apply `index` with the same palette: `median` filters channels independently and creates out-of-palette colors.
22. Prefer `bilateral` over `blur` to simplify an image before segmentation: `blur` mixes across edges and creates halos of thin spurious regions around objects.
23. Do not blur a mask with sigma < ~0.8 px to measure distance to its contour: the slope is wrong and the effect leaks inside the whole shape. Use at least 0.8 px and lower the opacity instead, verifying at preview scale.
24. Cut values to `[0,255]` before saving as PNG; larger values produce a 16-bit file that looks black.

## Math Expressions
25. Double-quoted math expressions (`fill`, `eval`) may be multiline. Spacing rules:
    - **Spaces** around `=`, `+`, `-`, and after commas in control-flow (`for ()`, `while ()`, `do ()`, `if ()`, `repeat()`, `fill()`, `expr()`).
    - **No spaces** around `*`, `/`, `==`, `>=`, `<=`, `>`, `<`, `%`, `?`, `:`, or after commas in regular calls (`f(x,y,z)`).
    - **No space before `(`** in calls (`f(x,y)`, not `f (x,y)`), except control-flow (`for ()`, `while ()`, `do ()`, `repeat ()`, `if ()`).
    - Ex: `z = (x*y + 5)%8` (not `z = (x * y + 5) % 8`).
26. Use `x%` (not `x/100`) and `angle°` (not `angle*pi/180`). **Exception:** never use `%` as a percentage when followed by an operand or a sign, as it parses as modulo (`0.4%+2%*x` silently evaluates to `0`); write decimals instead (`0.004 + 0.02*x`).
27. `mod()` and `clamp()` do not exist; use `x%y` and `cut(value,min,max)`. Always clamp a value before raising it to a non-integer power (`cut(x,0,255)^gamma`): a negative base returns `nan`, and a single `nan` spreads across the whole image through recursive filters like `blur`.
28. Prefer `cond?expr_if:expr_else;` and `cond?expr_if;` over `if(cond,expr_if,expr_else);` / `if(cond,expr_if)` when branches are short enough. Both branches of `cond?a:b` must return values of the same dimension (`cond?[a,b]:[0,0]`, not `cond?[a,b]:0`).
29. Always specify coordinates explicitly when reading another buffer with `i(#ind,...)`: omitted coordinates default to the **current pixel (and channel)**, not `0`. Pass `y = 0` for 1D buffers (`i(#ind,x,0)`, not `i(#ind,x)`), and pass `0,0` for `z,c` when reading a 1-channel buffer from a multi-channel `f[img]` (`i(#ind,x,y,0,0)`, otherwise channels `c > 0` silently read `0`).
30. Note the distinct signatures of `i()` and `I()`: `i(#ind,x,y,z,c,interpolation,boundary)` vs. `I(#ind,x,y,z,interpolation,boundary)` (no `c` argument in `I()`).
31. In `eval` on `spectrum > 1`: scalar-returning expr evaluates **once per channel (`c`)**; vector-returning expr (ending with `I` or `I(x,y,z) = ...`) evaluates **once per pixel `(x,y,z)`**. Mutate multi-channel pixel in place via `I(x,0,0) = ...` (or `I(x,y,z) = ...`); `I = ...` only modifies a local var.
32. For scattering/binning values across images (e.g., histograms), use `eval` **without image selection** + explicit loop (`eval "for (k = 0, k<w#0, ++k, ...)"`) for sequential, single-pass, race-free accumulation.
33. Pre-assemble composite math expressions outside tight loops (`train_expr=$p1$p2`). Avoid ad-hoc math macros (`f(x) = [...]`) right after large `\`-continued library strings; prefer inline assignments (`IN = [...];`).

## G'MIC-Qt GUI & Filter Parameters
34. Prefix main filter cmd with `fx_`; optional custom preview cmd uses `<main_name>_preview`.
35. Close every opened `#@gui <b>Folder</b>` with `#@gui _` as the last `#@gui` line of the file; otherwise, concatenating files into `user.gmic` nests subsequent filters inside that folder.
36. Ship a single `#@gui` interface in English. Avoid separate `#@gui_xx` localized blocks: each creates a second filter entry requiring a matching `hide()`, and shows up twice if paths differ. If translations are desired, add them right below each parameter as a small gray `note`:
~~~
#@gui : note = note("<small><span color="#888888"><i>Translated Label</i></span></small>")
~~~
    Notes are not arguments: they change neither parameter numbering nor the `_preview` status string.
37. Start `#@gui` params with these exact 3 lines:
~~~
#@gui : Description = note{"<span color="#FF7024"><b>Description:</b></span> \
# A one-line description of what the filter does. Keep it short and concise.
#@gui : "}, sep = separator()
~~~
38. End `#@gui` params with these exact 2 lines (`YYYY/MM/DD` = today's date; keep **exact 6 non-breaking spaces** before `Latest Update:`):
~~~
#@gui : sep = separator()
#@gui : note = note("<small>Author: <i>Author Name</i>.      Latest Update: <i>YYYY/MM/DD</i>.</small>")
~~~
39. Format parameter names in APA Title Case. Append ` (%)`, ` (px)`, or ` (deg.)` for percentages, pixels, or degrees. Never write HTML in a parameter name: G'MIC-Qt strips tags, and any `=` inside an attribute breaks parsing (`"Error parsing filter parameters"`).
40. Keep `choice()` items short: a single long item widens the whole panel and adds a horizontal scrollbar. Omit leading `0` when the first item is default; specify 0-based default (`choice{default,...}`) when source preset uses a non-zero default.
41. Prefix randomizable param types with `~` (`Color = ~color(255,255,255)`).
42. Include `Random Seed` only if preview closely matches final rendered output.
43. Group related params (e.g., "Colors", "Geometry") between two `separator()` entries, with group header note right after first separator:
~~~
#@gui : note = note("<small><span color="#FF5C40"><b>Colors:</b></span></small>")
~~~
44. Keep the parameter count concise (aim for ≤15 parameters, 20 max). Before adding a parameter, prefer a good automatic value or deriving it from an existing control; remove options users rarely change or whose effect duplicates another parameter.
45. Ensure every active parameter visibly affects the output; if a mode computes results differently, connect the parameter to that computation or gray it out from `_preview` via the status string (`u "{}{}_1{}_2..."`, where `_1` = grayed out and `_2` = enabled).
46. Express sizes as percentages of image dimensions, and compute expensive shapes at a capped resolution (e.g., ≤1600 px) before upscaling, keeping previews fast (<10 s) and consistent with final output.
47. No default arg values in `fx_*` cmds (avoid `${1=10}`); G'MIC-Qt always passes all parameter values.
48. If >6 params, unpack into named vars at cmd start instead of `$1`, `$2`, etc.:
~~~
seed,randomize,nbd,dsz,imode,istr,flo,swi,det,palsel,r1,g1,b1,r2,g2,b2,pr,pg,pb=${1-19}
~~~

## Testing & Robustness
49. Test execution against a recent G'MIC version via Python binding (`pip install gmic`).
50. Test filters across edge cases: RGB, RGBA, and grayscale images; multiple input layers; 1×1, very narrow, and uniform images; and all parameters at both minimum and maximum values.
51. Test each parameter **alone** from its default value in every filter mode and verify a measurable difference in output (all-min/all-max sweeps do not reveal parameters with no effect).
52. Inspect intermediate results (masks, layers, covered areas), not only the final composite—a plausible result can hide empty layers.
53. If a filter outputs either a flattened image or separate layers, verify that merging the output layers reproduces the flattened image **identically**.
54. After fixing a bug, re-inspect the default result and re-tune effect strengths that may have been hidden by the bug.