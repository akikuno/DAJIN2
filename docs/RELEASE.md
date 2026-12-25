<!-- TEMPLATE
# v0.0.0 (yyyy-mm-dd)
## 💥 Breaking
## 📝 Documentation
## 🚀 Performance
## 🌟 New Features
## 🐛 Bug Fixes
## 🔧 Maintenance
## ⛔️ Deprecated
+ commitMessage. Issue [#XX](https://github.com/akikuno/DAJIN2/issues/XX) [[Commit Detail](https://github.com/akikuno/DAJIN2/commit/xxxxx)]
-->

<!-- ############################################################# # -->

# v0.9.4 (2026-12-25)

> [!IMPORTANT]
> **Allele assignments and percentages may change from v0.8.0-v0.9.3.**
> We recommend re-running analyses performed with these versions if the samples contain, or may contain, deletion, insertion, or inversion alleles.
> Re-running is also recommended for libraries in which most reads come from one strand, regardless of the version used, because mutations could be missed (see below).
>
> **`POS` of `<DEL>` and `<INV>` in VCF files is now one base smaller** to follow the VCF specification (see below). Do not mix VCF files from different versions.

## 💥 Breaking

- Support Python 3.11-3.13. Python 3.10 is no longer supported because it reached end-of-life in October 2026.

## 🐛 Bug Fixes

- Fix a bug introduced in v0.8.0 that could assign reads to the wrong allele. In particular, wild-type reads could be reported as a large deletion allele.
  The previous score ignored the parts of a read that did not align to an allele, which favored shorter alleles. The new score takes the whole read into account.

- Count each read base only once when a read is split into overlapping alignments.
  Reads could otherwise be assigned to an allele containing a duplicated sequence.

- Fix true mutations being discarded as strand bias when most reads in the library come from one strand.
  The strand ratio of a mutation or cluster is now compared with that of the whole sample, so alleles are no longer missed or merged for this reason.

- Fix mutations at a frequency of 20% or less being missed when the control has no errors around the site. This was introduced in v0.8.0.

- Fix reads of minor alleles (fewer than 5 reads) being reassigned to the wrong allele when one allele name contains another (e.g., `control` and `control_flox`).

- Fix sequence reconstruction from MIDSV tags when an insertion is immediately followed by a deletion.
  A wrong base was added to the sequence, or the analysis stopped with an `UnboundLocalError`. This affected predicted structural variant alleles and VCF output.

- Color deleted or substituted bases that immediately follow an insertion in the HTML report.
  They were previously displayed as if they matched the reference.

- Fix the following errors in VCF output:
  - Predicted inversions were not reported.
  - Deletions immediately following an insertion were not reported.
  - Unsequenced ends of an allele were reported as deletions.
  - Inversions on the minus strand had a wrong start position.
  - `POS` and `REF` of `<DEL>` and `<INV>` pointed to the first affected base. They now indicate the preceding base, as the VCF specification requires. `END`, `SVLEN`, and `SEQ` keep the same definition.

- Fix samples being silently skipped in batch mode when an optional column (e.g., `genome`) was empty. This was introduced in v0.8.0.
  Empty values in required columns now raise an error.

## 🔧 Maintenance

- Add regression tests for the fixes above, including tests that classify synthetic reads of known origin (deletion, insertion, inversion, and duplication) through mapping, MIDSV conversion, and classification.
