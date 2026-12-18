# Multicomponent databases

## COST 507 (`COST507.tdb`)

I. Ansara, A. T. Dinsdale, M. H. Rand (eds.), *COST 507: Thermochemical database for light metal
alloys*, Vol. 2, Office for Official Publications of the European Communities, Luxembourg, 1998
(EUR 18499 EN). Version: Round II, January 1999 (frozen version), as stated in the file header.

**Changes:** none.

## MatCalc open databases (`mc_al_v2036-utf.tdb`, `mc_fe_pycalphad.tdb`, `mc_ni_v2036.tdb`)

E. Povoden-Karadeniz et al., TU Wien. Open thermodynamic databases for MatCalc,
https://www.matcalc.at/index.php/databases/open-databases

| File in this folder | Original database | Version | Changed? |
|---|---|---|---|
| `mc_al_v2036-utf.tdb` | `mc_al_v2.036.tdb` | 2.036 (3 Oct 2023) | no, identical to the original (renamed only) |
| `mc_fe_pycalphad.tdb` | `mc_fe_v2.062.tdb` | 2.062 (8 Nov 2024) | yes, see below |
| `mc_ni_v2036.tdb` | `mc_ni_v2.036.tdb` | 2.036 (20 Aug 2024) | yes, see below |

Note: the MatCalc website currently offers mc_al 2.037; this work used 2.036.

**License:** As on the MatCalc website, the MatCalc open databases are made available under the
[Open Database License (ODbL) 1.0](http://opendatacommons.org/licenses/odbl/1.0/); any rights in individual contents of the databases
are licensed under the [Database Contents License (DbCL) 1.0](http://opendatacommons.org/licenses/dbcl/1.0/). The files in this folder are
redistributed under the same terms. The modified files (`mc_fe_pycalphad.tdb`, `mc_ni_v2036.tdb`)
are derivative databases and are likewise made available under the ODbL 1.0, with their individual
contents under the DbCL 1.0. The original header comments and copyright statements are kept in
each file.

### Changes made for use with pycalphad 0.9.2

The original files contain MatCalc-specific commands and syntax errors that the pycalphad TDB parser
does not accept. Changes are limited to these; commands that were removed are kept as comment lines
(`$ …`) so that they remain visible in the file. **No parameter of the LIQUID phase was changed**
(checked by comparing every LIQUID command of the original and the modified file). The surface
tension calculations in this work use only the LIQUID phase.

**`mc_ni_v2036.tdb`** (compared with the original `mc_ni_v2.036.tdb`)

| Change | Number |
|---|---|
| MatCalc commands commented out: `REFERENCE_ELEMENT`, `ATTACH_CONTRIBUTION`, `ADD_COMPOSITION_SET` | 1 + 1 + 9 |
| Vacancy formation parameters `HMVA` commented out (MatCalc-specific) | 13 |
| Upper temperature limit `6000.00.00` corrected to `6000.00`: `G(SIGMA,FE:CR:FE;0)`, `G(SIGMA,FE:CR:MN;0)` | 2 |
| Reference list block commented out | 1 |

**`mc_fe_pycalphad.tdb`** (compared with the original `mc_fe_v2.062.tdb`); commented-out lines are
marked `[REMOVED FOR PYCALPHAD]`

| Change | Number |
|---|---|
| MatCalc commands commented out: `REFERENCE_ELEMENT`, `ATTACH_CONTRIBUTION`, `ADD_COMPOSITION_SET` | 14 |
| Vacancy formation parameters `HMVA` commented out | 21 |
| MatCalc phase descriptions (`> text >>`) removed from the `PHASE` lines (descriptive text only, the phase models are unchanged; includes LIQUID) | about 120 |
| Missing `!` between two parameters added: `G(BCC_B2,SI:NI:VA;0)`/`G(BCC_B2,NI:SI:VA;0)`, `L(LAVES_PHASE,CR,FE:MO;0)`/`L(LAVES_PHASE,CR,FE:W;0)`, `L(LAVES_PHASE,MN,TI:NI;0)`/`L(LAVES_PHASE,TI:MN,NI;0)` | 3 |
| Separator corrected: `G(G_PHASE;FE:CU:SI;0)` → `G(G_PHASE,FE:CU:SI;0)` | 1 |
| Upper temperature limit `6000.00.00` corrected: `G(SIGMA,FE:CR:FE;0)`, `G(SIGMA,FE:CR:MN;0)` | 2 |
| Undefined type-definition characters removed from `PHASE` commands (e.g. `CEMENTITE`, `CORUND`) | several |
| Parameters with wildcard sublattices removed: `L(LAVES_PHASE,CO,CR:*;0)`, `L(LAVES_PHASE,*:CO,CR;0)`, `L(LAVES_PHASE,CO,FE:*;0)`, `L(LAVES_PHASE,*:CO,FE;0)`, `L(LAVES_PHASE,CO,MO:*;0)`, `L(LAVES_PHASE,CO,W:*;0)`, `L(LAVES_PHASE,*:CO,MO;0)`, `L(LAVES_PHASE,*:CO,W;0)`, `L(GAMMA_PRIME,*:CR,NI;0)`, `G(BCC_DISL,*:C,VA;1)`, `G(BCC_DISL,*:N,VA;1)` | 11 |
| Duplicated temperature range `; 6000.00 N ; 6000.00 N` reduced to one: `G(PDMN_B2,MN:PD;0)`, `G(PDMN_B2,PD:MN;0)` | 2 |
| Stray characters before `!` removed: `REF_POV23` in `G(GAMMA_PRIME,NI:FE;0)`, `$` in `L(MNNI,MN,NI:NI;2)`, `KOZE10` in two `BCC_DISL` parameters | 4 |

A complete line-by-line list can be produced with `diff <original> <file in this folder>`; the
original files can be downloaded from the MatCalc website (current versions) or obtained from TU Wien.
