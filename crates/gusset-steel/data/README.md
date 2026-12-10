# Catalog data

`catalog.json` holds three-steel's catalog (`fixtures/eu-steel.json` and `uk-steel.json`, three-steel
9f1e13d) with the keys renamed to snake_case (`flangeWidth` is `flange_width`, `rectHollow` is
`rect_hollow`) and `displayName` as `name`; no value is changed. `../testdata/sections.json` holds
three-steel's section outlines (`fixtures/sections`), rounded to 1e-9, to test the outlines against.
`NOTICE.md` credits the tables the dimensions come from.
