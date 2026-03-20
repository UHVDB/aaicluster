# Contributing to UHVDB/toolkit

Thank you for considering contributing to the UHVDB/toolkit pipeline! This document provides guidelines for contributing to the project.

## Table of Contents

- [Code of Conduct](#code-of-conduct)
- [Getting Started](#getting-started)
- [How to Contribute](#how-to-contribute)
  - [Reporting Bugs](#reporting-bugs)
  - [Suggesting Enhancements](#suggesting-enhancements)
  - [Contributing Code](#contributing-code)
- [Development Guidelines](#development-guidelines)
  - [Branch Naming](#branch-naming)
  - [Commit Messages](#commit-messages)
  - [Code Style](#code-style)
- [Pull Request Process](#pull-request-process)
- [Testing](#testing)
- [Documentation](#documentation)

## Code of Conduct

By participating in this project, you agree to maintain a respectful and inclusive environment. Please be considerate and professional in all interactions.

## Getting Started

1. **Fork the repository** on GitHub
2. **Clone your fork** locally:
   ```bash
   git clone https://github.com/YOUR-USERNAME/toolkit.git
   cd toolkit
   ```
3. **Add the upstream repository**:
   ```bash
   git remote add upstream https://github.com/UHVDB/toolkit.git
   ```
4. **Create a new branch** for your changes:
   ```bash
   git checkout -b feature/your-feature-name
   ```

## How to Contribute

### Reporting Bugs

If you find a bug, please create an issue on GitHub with:

- **Clear title** describing the problem
- **Detailed description** of the bug
- **Steps to reproduce** the issue
- **Expected behavior** vs. actual behavior
- **Environment information**:
  - Nextflow version
  - Container engine (Docker/Singularity/etc.)
  - Operating system
  - Pipeline version
- **Relevant logs** or error messages
- **Sample data** if applicable (or description of data characteristics)

**Example:**

```
Title: MEGAHIT assembly fails with large metagenomic datasets

Description:
When running the pipeline with datasets larger than 100M reads, the MEGAHIT
assembly step fails with an out-of-memory error, even when sufficient memory
is available.

Steps to reproduce:
1. Run pipeline with --input large_dataset.csv
2. Use --assembler megahit
3. Observe error in work directory

Environment:
- Nextflow: 24.10.0
- Container: Docker 24.0.6
- OS: Ubuntu 22.04
- Pipeline version: 1.0.1
- Memory allocated: 128 GB
```

### Suggesting Enhancements

We welcome suggestions for new features! Please create an issue with:

- **Clear title** describing the enhancement
- **Detailed description** of the proposed feature
- **Use case** - why is this feature needed?
- **Possible implementation** (if you have ideas)
- **Examples** from other pipelines or tools (if applicable)

### Contributing Code

We welcome code contributions! Here's how to contribute:

1. **Check existing issues** to see if someone is already working on it
2. **Create an issue** describing what you plan to work on
3. **Fork and clone** the repository
4. **Create a branch** following our naming conventions
5. **Make your changes** following our coding guidelines
6. **Test your changes** thoroughly
7. **Submit a pull request** following the PR template

## Development Guidelines

### Branch Naming

Use descriptive branch names following this pattern:

- `feature/description` - for new features
- `fix/description` - for bug fixes
- `docs/description` - for documentation updates
- `refactor/description` - for code refactoring
- `test/description` - for test additions/modifications

**Examples:**
- `feature/add-spades-assembler`
- `fix/checkv-memory-issue`
- `docs/update-parameters`

### Commit Messages

Write clear, descriptive commit messages:

- Use present tense ("Add feature" not "Added feature")
- Use imperative mood ("Move cursor to..." not "Moves cursor to...")
- Limit first line to 72 characters
- Reference issues and pull requests when relevant

**Good examples:**
```
Add support for metaSPAdes assembler

- Implement metaSPAdes process in modules/
- Add configuration parameters
- Update documentation
- Closes #123
```

**Bad examples:**
```
fixed stuff
updates
wip
```

### Code Style

#### Nextflow Code

- Follow [Nextflow DSL2 best practices](https://www.nextflow.io/docs/latest/dsl2.html)
- Use meaningful variable and process names
- Add comments for complex logic
- Use 4 spaces for indentation (no tabs)
- Keep lines under 120 characters when possible
- Use single quotes for strings unless interpolation is needed

**Example:**
```groovy
process EXAMPLE_PROCESS {
    tag "$meta.id"
    label 'process_medium'

    conda "bioconda::tool=1.0"
    container "${ workflow.containerEngine == 'singularity' ?
        'https://depot.galaxyproject.org/singularity/tool:1.0' :
        'biocontainers/tool:1.0' }"

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("*.out"), emit: results
    path "versions.yml"           , emit: versions

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    tool \\
        $args \\
        -input $reads \\
        -output ${prefix}.out

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        tool: \$(tool --version | sed 's/tool version //')
    END_VERSIONS
    """
}
```

#### Python/R Scripts

- Follow PEP 8 for Python
- Use meaningful variable names
- Add docstrings for functions
- Include type hints where appropriate (Python)
- Add comments for complex algorithms

#### Configuration Files

- Use consistent formatting
- Group related parameters together
- Add comments explaining non-obvious settings
- Follow existing patterns in the codebase

## Pull Request Process

1. **Update documentation** - Ensure README, PARAMETERS.md, and other docs are updated
2. **Add tests** - Include tests for new features when applicable
3. **Update CHANGELOG** - Add entry describing your changes
4. **Ensure all tests pass** - Run the test suite locally
5. **Fill out the PR template** completely
6. **Request review** - Tag relevant maintainers
7. **Address feedback** - Respond to review comments promptly
8. **Keep PR focused** - One feature/fix per PR when possible

### PR Template

When creating a PR, include:

```markdown
## Description
Brief description of changes

## Motivation
Why are these changes needed?

## Changes
- List of specific changes made

## Testing
- [ ] Tested locally with test profile
- [ ] Tested with real data
- [ ] All existing tests pass
- [ ] Added new tests (if applicable)

## Documentation
- [ ] Updated README.md
- [ ] Updated PARAMETERS.md
- [ ] Updated CHANGELOG.md
- [ ] Updated relevant documentation

## Related Issues
Closes #XXX
Related to #YYY
```

## Testing

Before submitting a PR, test your changes:

### Local Testing

```bash
# Run with test profile
nextflow run . -profile test,docker

# Test with your changes
nextflow run . -profile docker --input test_data.csv --outdir results
```

### Test Checklist

- [ ] Pipeline completes successfully
- [ ] Expected output files are created
- [ ] MultiQC report generates correctly
- [ ] No errors in logs
- [ ] Memory/CPU usage is reasonable
- [ ] Works with both Docker and Singularity (if possible)

## Documentation

Good documentation is crucial! When contributing:

1. **Update relevant .md files**:
   - README.md for high-level changes
   - PARAMETERS.md for new parameters
   - USAGE.md for workflow changes
   - OUTPUTS.md for new output files
   - CITATIONS.md for new tools

2. **Add inline comments** for complex code

3. **Update process documentation** in module files

4. **Keep documentation style consistent**

## Questions?

If you have questions about contributing:

- **Create an issue** with the "question" label
- **Check existing issues** - your question may already be answered
- **Review documentation** - USAGE.md and PARAMETERS.md may help

## Recognition

Contributors will be acknowledged in:
- GitHub contributors list
- CHANGELOG.md entries
- Future publications (for significant contributions)

Thank you for contributing to UHVDB/toolkit! 🦠🧬
