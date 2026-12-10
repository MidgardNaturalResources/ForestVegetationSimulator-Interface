# rFVS code update: output strings are passed to `.C` with no room to write

Status: not fixed. Found while reviewing the C-interface language in `rfvsOverview.Rmd`. No rFVS or FVS code has been changed.

## Summary

Two rFVS functions pass empty strings (`""`) to compiled code that writes up to 26 to 40 characters into them:

- `fvsGetStandIDs()` (`rFVS/R/fvsGetStandIDs.R`, line 12)
- `fvsGetSpeciesCodes()` (`rFVS/R/fvsGetSpeciesCodes.R`, lines 20-21)

R gives `.C` a buffer for each character argument that is exactly as long as the string passed in, and the manual states that compiled code cannot lengthen it. An empty string therefore has room for only the terminating NUL. The FORTRAN routines write the full values into those buffers, which is a buffer overrun. R's own check (`options(CBoundsCheck = TRUE)`) reports it as an error. Without that option the overrun goes undetected, and in a test it did not change the returned values. It is undefined behavior and can corrupt memory.

The fix that is needed is small: pass strings that are already as long as the longest value the compiled code writes.

## Background: how `.C` handles character arguments

From *Writing R Extensions*, section 5.2, "Interface functions .C and .Fortran" (https://cran.r-project.org/doc/manuals/r-release/R-exts.html#Interface-functions-_002eC-and-_002eFortran):

> Special care is needed in handling character vector arguments in C (or C++). On entry the contents of the elements are duplicated and assigned to the elements of a `char **` array, and on exit the elements of the C array are copied to create new elements of a character vector. This means that the contents of the character strings of the `char **` array can be changed, including to `\0` to shorten the string, but the strings cannot be lengthened.

The same section recommends `.Call` over `.C` when character vectors are modified. Writing past the end of an element is outside what `.C` supports.

## Where rFVS passes character arguments to `.C`

Only the two functions in the first block pass strings that the compiled code writes into. Every other call passes strings that the compiled code only reads.

| rFVS function | `.C` routine | Character arguments | Direction |
|---|---|---|---|
| `fvsGetStandIDs` | `CfvsStandID` | `standid`, `standcn`, `mgmtid`, `caseID` | **output, written by FVS** |
| `fvsGetSpeciesCodes` | `CfvsSpeciesCode` | `fvs_code`, `fia_code`, `plant_code` | **output, written by FVS** |
| `fvsGetTreeAttrs`, `fvsSetTreeAttrs` | `CfvsTreeAttr` | `name`, `action` | input only |
| `fvsGetSpeciesAttrs`, `fvsSetSpeciesAttrs` | `CfvsSpeciesAttr` | `name`, `action` | input only |
| `fvsGetEventMonitorVariables`, `fvsSetEventMonitorVariables` | `CfvsEvmonAttr` | `name`, `action` | input only |
| `fvsGetSVSObjectSet` | `CfvsSVSObjData`, `CfvsFFEAttrs` | `name`, `action` | input only |
| `fvsUnitConversion` | `CfvsUnitConversion` | `name` | input only |
| `fvsSetCmdLine` | `CfvsSetCmdLine` | `cl` | input only (see "Related input check") |

`CfvsCloseFile` exists in `apisubsc.c` but no rFVS function calls it.

## The two affected routines

Source: `base/apisubs.f` in https://github.com/MidgardNaturalResources/ForestVegetationSimulator (read at commit `f6ea292`, 5 June 2026).

### `fvsStandIDC` (`apisubs.f`, line 1025)

```fortran
character(c_char), dimension(len(NPLT  )+1), bind(c) :: sID
character(c_char), dimension(len(DBCN  )+1), bind(c) :: sCN
character(c_char), dimension(len(MGMID )+1), bind(c) :: mID
character(c_char), dimension(len(CASEID)+1), bind(c) :: mCase
...
do i=1,ncsID
  sID(i)=NPLT(i:i)
enddo
sID(ncsID+1)=char(0)
```

It copies `len_trim` characters of each value and then a NUL. The declared sizes come from:

| Value | Fortran variable | Declared length | Written (maximum) | Where declared |
|---|---|---|---|---|
| stand ID (`standid`) | `NPLT` | 26 | 26 characters + NUL | `common/PLOT.F77` |
| stand control number (`standcn`) | `DBCN` | 40 | 40 + NUL | `common/PLOT.F77` |
| management ID (`mgmtid`) | `MGMID` | 4 | 4 + NUL | `common/PLOT.F77` |
| case ID (`caseID`) | `CASEID` | 36 | 36 + NUL | `dbsqlite/DBSCOM.F77` |

### `fvsSpeciesCodeC` (`apisubs.f`, line 960)

```fortran
character(c_char), dimension(5), bind(c) :: fvs_code
character(c_char), dimension(5), bind(c) :: fia_code
character(c_char), dimension(7), bind(c) :: plant_code
```

It writes `len_trim(JSP(indx))`, `len_trim(FIAJSP(indx))` and `len_trim(PLNJSP(indx))` characters plus a NUL. `JSP` and `FIAJSP` are `CHARACTER*4` and `PLNJSP` is `CHARACTER*6` (`common/PLOT.F77`), so the maximum written is 4, 4 and 6 characters plus a NUL.

### What R provides today

`.C("CfvsStandID", standid="", standcn="", mgmtid="", caseID="")` gives each argument a buffer of one byte (the NUL). The routine writes up to 27, 41, 5 and 37 bytes into them. `fvsGetSpeciesCodes` has the same problem for each of the `maxspecies` rows, with 5, 5 and 7 bytes written into one-byte buffers.

## Evidence

All tests used R 4.3.3 on Ubuntu 24.04. The FVS library is not available in that environment, so the tests used a small C function that mimics what the FORTRAN routine does (writes `n` characters into a string). **The two rFVS functions themselves have not been run under `CBoundsCheck`.** See "Acceptance tests".

Test C code (`t.c`):

```c
#include <string.h>
void fill(char **s, int *n, int *len_in) {
  *len_in = (int) strlen(*s);
  memset(*s, 'A', *n); (*s)[*n] = 0;
}
```

Build and run with `R CMD SHLIB t.c`, then:

```r
dyn.load("t.so")
options(CBoundsCheck = TRUE)
.C("fill", s = "", as.integer(3), as.integer(0))
```

| Test | Result |
|---|---|
| `CBoundsCheck = TRUE`, empty string, C writes 3, 30 or 300 characters | `Error: array over-run in .C("fill") in character argument 1, element 1` (all three) |
| `CBoundsCheck = TRUE`, string of 3, 8, 30 or 300 blanks, C writes the same number of characters | no error |
| Default options, empty string, C writes 3 characters | no error |
| Default options, empty string, C writes 200 characters | R process aborted: `malloc(): corrupted top size` |
| Default options, four empty strings, C writes 26, 40, 4 and 36 characters (the `fvsStandIDC` sizes) | no error in three runs; the returned strings had the written lengths |

Reading of the results: the overrun is real and R's checker flags it. Small overruns often go unnoticed because of allocator slack, which may be why FVSOnline appears to work. Large ones corrupt the heap. I have no evidence about failures in the field in either direction.

## Who is affected

- `fvsGetStandIDs`: called after every stand in the FVSOnline foreground run (`fvsOL/R/server.R`, line 4695), in `fvsInteractRun` (`rFVS/R/fvsInteractRun.R`, lines 109, 123 and 149) and in the custom run scripts for Acadian, Adirondack and Hi (`fvsOL/inst/extdata/customRun_fvsRun*.R`).
- `fvsGetSpeciesCodes`: called by `fvsGetSVSObjectSet` and by the custom run scripts.

## Suggested fixes

### Fix A (recommended): pass pre-sized strings, R code only

Pass strings that are blank-filled to the maximum length the routine writes. `.C` returns each string up to the first NUL, so the returned values are the same as today (no trailing blanks), because the FORTRAN routines write a NUL after the last character.

`rFVS/R/fvsGetStandIDs.R`:

```r
fvsGetStandIDs <-
function()
{
  # R gives .C a buffer as long as the string passed in, and compiled code cannot
  # lengthen it (Writing R Extensions, section 5.2). The lengths are the declared
  # lengths of NPLT, DBCN, MGMID and CASEID in FVS.
  .C("CfvsStandID",standid=strrep(" ",26),standcn=strrep(" ",40),
     mgmtid=strrep(" ",4),caseID=strrep(" ",36),
     PACKAGE=get(".FVSLOADEDLIBRARY",envir=.GlobalEnv)$pgm)
}
```

`rFVS/R/fvsGetSpeciesCodes.R` (the pre-sized strings can be created once, outside the loop, because `.C` copies its arguments):

```r
  fvs.blank = strrep(" ",4); fia.blank = strrep(" ",4); plant.blank = strrep(" ",6)
  for (i in 1:maxsp) {
    ans = .C("CfvsSpeciesCode",fvs_code=fvs.blank,fia_code=fia.blank,
             plant_code=plant.blank,indx=as.integer(i),
             PACKAGE=get(".FVSLOADEDLIBRARY",envir=.GlobalEnv)$pgm)
    all = rbind(all,c(ans[[1]],ans[[2]],ans[[3]]))
  }
```

Limits of Fix A: the lengths are copied into the R code and must be updated if FVS changes the declared lengths of these variables (`NPLT`, `DBCN`, `MGMID`, `CASEID`, `JSP`, `FIAJSP`, `PLNJSP`). Use generous values if that is a concern; extra length is harmless because the routines end each string with a NUL.

### Fix B (hardening, needs an FVS change): pass the buffer lengths

Add an `int *` length argument for each output string to `fvsStandIDC`, `fvsSpeciesCodeC` and the C wrappers in `apisubsc.c`, and have the FORTRAN truncate to it. Then an undersized buffer from R can no longer be overrun, whatever R passes. It changes the interface between rFVS and the FVS libraries, so the two must be released together (`fvsLoad` already checks that the expected symbols are present, but not their argument lists). Do this only if the team wants protection against future mismatches. R would still need to pass pre-sized strings, so Fix B builds on Fix A.

### Fix C (largest change): use `.Call`

R's manual recommends `.Call` when character vectors are modified. A C function that builds the result with `mkChar` and returns an R list removes the problem, but it replaces the `.C` interface for these two functions and needs C code that includes `Rinternals.h`. Not recommended unless the interface is being reworked anyway.

## Related input check (lower priority)

`fvsSetCmdLine` passes `cl` to `CfvsSetCmdLine` and `fvsSetCmdLineC` (`base/cmdline.f`, line 20) copies `lenCL` characters into a 255-character variable:

```fortran
character(c_char), dimension(255), bind(c) :: theCmdLine
character passCmdLine*255
do i=1,lenCL
  passCmdLine(i:i)=theCmdLine(i)
enddo
```

If `nchar(cl)` is more than 255, the loop writes past the end of the 255-character variable `passCmdLine` (a FORTRAN bounds violation; the reads from `theCmdLine` stay inside the string R passes). The R function does not check the length. Add a guard in `rFVS/R/fvsSetCmdLine.R` after the `nch` line:

```r
if (nch > 255) stop("cl is limited to 255 characters")
```

The attribute routines (`CfvsTreeAttr`, `CfvsSpeciesAttr`, `CfvsEvmonAttr`, `CfvsSVSObjData`, `CfvsFFEAttrs`, `CfvsUnitConversion`) already return code 4 for an out-of-range `nch`.

## Acceptance tests

Run with a real FVS library (the repository has `rFVS/tests/iet01.key` and `iet01.tre`).

1. Before the fix, reproduce: with `options(CBoundsCheck = TRUE)`, load a library, set the command line, stop at a stop point so that a stand is active (`fvsRun(1, -1)`), then call `fvsGetStandIDs()` and `fvsGetSpeciesCodes()`. Expected before the fix: an "array over-run" error for each. This has not yet been confirmed with the real library.
2. After the fix, the same calls complete without error and return the same values as before (same names, same strings without trailing blanks).
3. Run a complete foreground FVSOnline run and one custom run script (for example Acadian) with `options(CBoundsCheck = TRUE)` set in the child session. There should be no over-run errors.
4. Optionally, add this as a regression script in `rFVS/tests/` (the folder currently holds only the example keyword and tree files).

## Documentation follow-up (`rfvsOverview.Rmd`)

After the code is fixed, update these statements in the function reference:

- `fvsGetStandIDs`, Calls: it currently says `.C("CfvsStandID", …)` "is called with four empty strings". It should say the call passes four blank strings of lengths 26, 40, 4 and 36.
- `fvsGetSpeciesCodes`, Arrays and variables: "The character buffers are 5, 5 and 7 characters long" should say the routine writes up to 4, 4 and 6 characters plus a NUL, and that rFVS passes blank strings of those lengths.

## Provenance

- R 4.3.3 (2024-02-29), Ubuntu 24.04; the R manual page above is the current release manual.
- FVS source: `MidgardNaturalResources/ForestVegetationSimulator`, commit `f6ea292` (5 June 2026).
- rFVS: `rFVS/DESCRIPTION` version 2024.07.01.
