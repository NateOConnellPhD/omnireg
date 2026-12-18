# Drop each term: likelihood-ratio tests

Refits the model without each fixed-effect term that no other term
contains (marginality) and compares it with the full model by a
likelihood-ratio test (REML fits are compared by ML).

## Usage

``` r
# S3 method for class 'regfit'
drop1(object, scope, ...)
```

## Arguments

- object:

  a fitted model

- scope:

  unused (all droppable terms)

- ...:

  unused
