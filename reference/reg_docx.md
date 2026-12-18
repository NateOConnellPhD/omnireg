# Write tables and plots to a Word document

Each argument becomes a native Word table (fitted models through
reg_table(); effects() results; ANOVA, effect-size, marginal-effect,
pooled-MI, power and univariable tables; data frames) or an image
(ggplot objects), in order, in the three-rule journal style, with
captions from the argument names. The document is written only to
\`file\`.

## Usage

``` r
reg_docx(..., file, landscape = FALSE, font_size = 10, width = 6, height = 4)
```

## Arguments

- ...:

  objects to write; names become captions

- file:

  path of the .docx file to write

- landscape:

  landscape pages

- font_size:

  table font size in points

- width, height:

  plot size in inches

## Value

the file path, invisibly
