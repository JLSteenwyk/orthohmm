# R1036. Continued group lines in Supplementary Data 1

Amendment to file parsing only, after R1033 (111788), before using
any article counts. Keep the original R1033 exclusions. The source
is the same unchanged workbook named in ORTHOBENCH_UNITS.md.
Neither new scoring conventions nor local predictions are involved.

No individual cell reached the generic 32,767-character bound in
the first reader. All three sheets nevertheless contained fragments.
Inspection of the OOXML text showed a recurring width of **32,759**
characters before adjacent rows with no group label. Seven lines
crossed this boundary. The first parser correctly withheld all three
sheets rather than counting these rows as predictions or silently
dropping incomplete identifiers. The raw workbook stays private.

## R1037. Can two lossless readers recover the same groups?

Before examining the new overlap scores, lock the observed split
boundaries (one-based Excel rows, column A):

| Sheet | First cell rows | Continuations |
| --- | --- | --- |
| OF3_Align_ST | 10, 12, 14, 16 | 11, 13, 15, 17 |
| OF3_DB | 28, 107 | 29, 108 |
| OF3_Linear | 1 | 2 |

- Read every nonempty cell in row order with openpyxl. Join the
  exact text of a 32,759-character cell with the very next physical
  row, without inserting or deleting any character. Require an
  unlabelled second text, no blank or gap and a shorter second cell.
  Reject an unlabelled cell at any other location. Require round-trip
  reconstruction of the original two cells.
- Independently collect cells by OOXML shared-string index in the
  three named sheets, verify sheet order, coordinates and text type.
  Start a new logical row only at a labelled group. Retain every
  character. Require identical physical and logical strings, in
  order, as well as exact agreement of all continuation boundaries.
- Check every reconstructed row with the original R1033 token and
  species rules. Require no invented characters or protein IDs.
  Keep all three extra species. Check disjoint memberships. Require
  consistency with the earlier inventory of physical rows. Report
  the seven pairs of coordinates, lengths and hashes, never the
  cell contents. No article contrast for any unresolved ambiguity.
- Use 1 CPU, 8 GiB, one hour; at least 200 GiB free before starting.
  Budget less than 5 MiB of receipts. Keep both R1033 and R1037,
  including failures. Only a newly eligible article sheet may enter
  the previously specified R1034 definitions; the main scoring,
  eligibility rules, controls and local analysis are unchanged.
