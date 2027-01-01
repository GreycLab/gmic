# G'MIC Coding Guidelines

## General
1. Use English for all filter names, parameters, variables, and comments.
2. Indent 2 spaces/level.
3. Keep all lines <120 chars (incl. indentation); wrap long lines with `\`.
4. Test execution against a recent G'MIC version via Python binding (`pip install gmic`).

## Command Pipeline
5. Whitespace splits pipeline items. Never put spaces around `=`/`:=` or unquoted in arg lists/assignments (`var=3`, not `var = 3`). Double-quote any arg or RHS math expr containing spaces (strings, or `+`/`-` per #17): `a,b:="50,50 - x"`, not `a,b:=50,50 - x` (splits into `a,b:=50,50`, `-`, `x`).
6. `$var`, `${var}`, `{expr}` do **not** expand inside `""` (only cmd args `$1`, `$2`, `$*` do). Leave `$var` and `{expr}` unquoted, concatenated with quoted literals (`echo $nb_iter" iterations"`, not `echo "$nb_iter iterations"`). Unquoted `$var` preserves internal spaces as one arg (`echo $var`). Prefer `$var`; use `${var}` **only** when immediately followed—even across adjacent `"` or `\` continuation—by a letter, digit, or `_` (`${_net_forward}"I(x,0,0) = ..."`, `${_nn_lib}\` + `"encode_in..."`; no braces in `$nb_iter" iterations"`, `$p1$p2`). Use `{_expr}` for concise float formatting in text/logs (`{_pi}` → `3.14159`).
7. Use `foreach { ... }` instead of `repeat $! l[$>] ... done done`.
8. Prefix `+cmd[sel]` to append output as a new image (`+mirror[0] x`, `+f[img] "255 - i"`, `+my_cmd[img]`) over cloning + in-place (`[img] f. "255 - i"`). Clone via `[sel]` alone (`[0]`, `[mblur]`); `dup` does not exist, and `+[sel]` is **not** a clone (standalone `+` = `add`, summing selection; no-op on 1 image).
9. Inside a custom cmd, only selected images are visible (re-indexed from `0`); caller labels are inaccessible unless passed as arg and fetched via `pass`. Helpers for `+my_cmd[sel]` must leave expected output on stack (end with `k[0]`, not fragile `rm[0,-1]`/`rm..`).
10. Name private helpers `_<command>_<suffix>`. Call via `_$0_<suffix>` whenever `$0` is that parent cmd (inside `fx_stamp`, write `_$0_noise`, not `_fx_stamp_noise`) so renames leave no stale calls. Use the literal name in: helper definitions (`_fx_stamp_noise :`), `*_preview` cmds, and helpers calling sibling helpers (since `$0` differs). No braces needed in `_$0_noise` (exception to #6).
11. Multi-image selections `[a,b]` are sorted by ascending index and deduplicated. Never assume `my_cmd[a,b]` exposes `[0]=a` and `[1]=b` unless `a<b` is guaranteed. Prefer passing single `[a]` (pass secondary index/name as arg, or create helper buffers like LUTs inside cmd).
12. Never wrap Booleans in `{}` in `if`/`elif`/`while` (`if round(x)>=pi`, not `if {round(x)>=pi}`). Keep compound conditions readable in one item by quoting spaces around `&&`/`||` (`if w==1" && "d==1`, not `if w==1&&d==1`).
13. Use `var:=expr`, not `var={expr}` (`x:=round(pi)`). Group closely related vars (image dimensions, range bounds, color/vector components) in one assignment `a,b,c:=expr_a,expr_b,expr_c` (`w0,h0,s0:=w,h,s`; `vmin,vmax:=im,iM`), not chained assignments (`w0:=w h0:=h...`). Don't group unrelated vars, wrap across lines if >120 chars, and keep interdependent expressions separate (not `a,b:=w/2,a*h`).
14. `endl` is deprecated/removed; use `done` or `}`.
15. Prefer cmd shortcuts (`r`=`resize`, `f`=`fill`, `c`=`cut`, `n`=`normalize`, `s`=`split`, `t`=`text`, `j`=`image`, `a`=`append`, `e`=`echo`, `w`=`window`, etc.) and standalone selection shortcuts (`.`=`[-1]`, `..`=`[-2]`, `...`=`[-3]`). Never use `.` inside `[...]` (`a[img,-1]`, not `a[img,.]`) or pass standalone `.`/`..` as `[image]` arg (`*[-2,-1]` or `mul[-1] [-2]`, not `*. ..`).
16. Create+fill in one step: `width,height,depth,spectrum,"expr"` instead of `width,height,depth,spectrum f. "expr"`. For grid side-effects (e.g., mini-batch), prefer `width,height,depth,spectrum,:$expr rm.` (`:` = parallel execution) over creating an image + `eval.`.

## Math Expressions
17. Double-quoted math expressions (`fill`, `eval`) may be multiline. Spacing rules:
    - **Spaces** around `=`, `+`, `-`, and after commas in control-flow (`for ()`, `while ()`, `do ()`, `if ()`, `repeat()`, `fill()`, `expr()`).
    - **No spaces** around `*`, `/`, `==`, `>=`, `<=`, `>`, `<`, `%`, `?`, `:`, or after commas in regular calls (`f(x,y,z)`).
    - **No space before `(`** in calls (`f(x,y)`, not `f (x,y)`), except control-flow (`for ()`, `while ()`, `do ()`, `repeat ()`, `if ()`).
    - Ex: `z = (x*y + 5)%8` (not `z = (x * y + 5) % 8`).
18. Use `x%` (not `x/100`) and `angle°` (not `angle*pi/180`).
19. `mod()` and `clamp()` do not exist; use `x%y` and `cut(value,min,max)`.
20. Prefer `cond?expr_if:expr_else;` and `cond?expr_if;` over `if(cond,expr_if,expr_else);` / `if(cond,expr_if)` when branches are short enough.
21. In `eval` on `spectrum > 1`: scalar-returning expr evaluates **once per channel (`c`)**; vector-returning expr (ending with `I` or `I(x,y,z) = ...`) evaluates **once per pixel `(x,y,z)`**. Mutate multi-channel pixel in place via `I(x,0,0) = ...` (or `I(x,y,z) = ...`); `I = ...` only modifies a local var.
22. For scattering/binning values across images (e.g., histograms), use `eval` **without image selection** + explicit loop (`eval "for (k = 0, k<w#0, ++k, ...)"`) for sequential, single-pass, race-free accumulation.
23. Pre-assemble composite math expressions outside tight loops (`train_expr=$p1$p2`). Avoid ad-hoc math macros (`f(x) = [...]`) right after large `\`-continued library strings; prefer inline assignments (`IN = [...];`).

## G'MIC-Qt GUI & Filter Parameters
24. Prefix main filter cmd with `fx_`; optional custom preview cmd uses `<main_name>_preview`.
25. Start `#@gui` params with these exact 3 lines:
~~~
#@gui : Description = note{"<span color="#FF7024"><b>Description:</b></span> \
# A one-line description of what the filter does. Keep it short and concise.
#@gui : "}, sep = separator()
~~~
26. End `#@gui` params with these exact 2 lines (`YYYY/MM/DD` = today's date; keep **exact 6 non-breaking spaces** before `Latest Update:`):
~~~
#@gui : sep = separator()
#@gui : note = note("<small>Author: <i>Author Name</i>.      Latest Update: <i>YYYY/MM/DD</i>.</small>")
~~~
27. Format parameter names in APA Title Case. Append ` (%)`, ` (px)`, or ` (deg.)` for percentages, pixels, or degrees.
28. In `choice()`, omit leading `0` when first item is default; specify 0-based default (`choice{default,...}`) when source preset uses a non-zero default.
29. Prefix randomizable param types with `~` (`Color = ~color(255,255,255)`).
30. Include `Random Seed` only if preview closely matches final rendered output.
31. Group related params (e.g., "Colors", "Geometry") between two `separator()` entries, with group header note right after first separator:
~~~
#@gui : note = note("<small><span color="#FF5C40"><b>Colors:</b></span></small>")
~~~
32. No default arg values in `fx_*` cmds (avoid `${1=10}`); G'MIC-Qt always passes all parameter values.
33. If >6 params, unpack into named vars at cmd start instead of `$1`, `$2`, etc.:
~~~
seed,randomize,nbd,dsz,imode,istr,flo,swi,det,palsel,r1,g1,b1,r2,g2,b2,pr,pg,pb=${1-19}
~~~
