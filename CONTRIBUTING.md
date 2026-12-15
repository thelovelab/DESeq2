# Contributing to DESeq2

## Questions about usage

If you have a question about usage of the software, do not post here.
Instead post to the [Bioconductor support
site](https://support.bioconductor.org).

This GitHub repo is to facilitate browsing of the code.

## Issues and pull requests

Issues and pull requests can only be created by collaborators as of Fall
2026, due to the volume of AI-generated issues. Every change to DESeq2
needs careful review to make sure it doesn’t break code or pipelines for
existing users. Minor bug fixes and small improvements to documentation
are welcome, but due to the influx of AI-generated content via GitHub,
please use the Bioconductor support site to reach out to the maintainer
about this.

## Pull request requirements

For collaborators submitting a pull request:

- **Unit tests must pass.** PRs that break existing unit tests will not
  be considered. Run `R CMD check` locally before submitting to verify
  that all tests pass.
- Keep changes focused. A PR that addresses one well-defined issue is
  much easier to review than one that mixes unrelated changes.
- Update documentation and the `NEWS` file as appropriate.

## Code of conduct

Please note that this project follows a [Code of
Conduct](https://thelovelab.github.io/DESeq2/CODE_OF_CONDUCT.md). By
participating you agree to abide by its terms.
