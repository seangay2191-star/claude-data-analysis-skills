# Well Range Parsing

Convert natural language well descriptions into explicit well lists.

## Plate layouts
- Standard 96-well: rows A–H, columns 1–12
- Standard 384-well: rows A–P, columns 1–24
- Standard 48-well: rows A–F, columns 1–8

## Parsing patterns

### Range within a row
"A1–A3" → [A1, A2, A3]
"B1:B6" → [B1, B2, B3, B4, B5, B6]

### Range across rows (same column)
"A1–D1" → [A1, B1, C1, D1]

### Block range
"A1–B3" → [A1, A2, A3, B1, B2, B3]  (row-major order)

### Shorthand row ranges
"rows A–C, column 1" → [A1, B1, C1]
"row A, columns 1–3" → [A1, A2, A3]

### Named groups
User may say things like:
- "STD1 in A1–A3" → standard at known concentration in those wells
- "columns 7–12, all rows" → H7, H8... etc., all rows A–H

## Replicate detection
- If the same concentration appears in 2 wells → duplicates
- If 3 wells → triplicates
- Group by concentration, average absorbance, compute CV%

## CV% formula
CV% = (std_dev / mean) * 100

Flag CV% > 10% as high variability.

## Blank handling
- Blank = 0 µg/mL standard OR user-specified buffer-only well
- Subtract mean blank absorbance from all wells before fitting
- If blank-subtracted values go negative, warn user
