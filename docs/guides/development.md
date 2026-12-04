# Development

If you are contributing to the codebase of tsoppy, we would like for you to read this section to familiarize yourself with the structure and guidelines of the project.

## Preparation

### Development environment setup

We recommend to install and use [**Visual Studio Code**](https://code.visualstudio.com/) for development but there might be other options more suitable if you are already familiar with them and if those support devcontainers. Download the appropriate version of Visual Studio Code and install it on your machine.

In order for you to use the devcontainer in this repository, you need to have [**Docker**](https://docs.docker.com/get-started/get-docker/) installed. Depending on your OS you should either go with [Docker Desktop](https://www.docker.com/products/docker-desktop/) or install [Docker Engine](https://docs.docker.com/engine/install/) for linux distributions. Also, consider the [VS Code docs for setting up Docker](https://code.visualstudio.com/docs/devcontainers/containers#_installation).

### Clone repository

Open VS Code, open a new terminal, navigate to the directory you want to clone the repository into and run `git clone https://github.com/InPreD/tsoppy.git`. Now open the folder you just cloned to enter the local copy of the repository.

### Start devcontainer

Run `git branch`. If you are in `main`, you can run the command `git switch develop` to get to the `develop` branch.

Open [`Extensions`](https://code.visualstudio.com/docs/configure/extensions/extensions) and install `Dev Containers` by Microsoft. Restart VS Code after the installation.

Open the [`Command Palette`](https://code.visualstudio.com/api/ux-guidelines/command-palette) and choose `Dev Containers: Rebuild and Reopen in Container`. VS Code will launch the devcontainer which contains all the dependencies you need for developing in this repository. You can add extensions according to your needs and suggest changes to the devcontainer definition if they are relevant to other developers.

> [!WARNING]
> If you are using MacOS, you have to define `UID`, `FULLNAME` and `MAIL` and set it to `id -u`, `git config --get user.name` and `git config --get user.email`, respectively, in your shell startup script (e.g. `.profile`, `.bashrc`, `.zshrc`)

## Recommended workflow

1. Create an [issue](https://github.com/InPreD/tsoppy/issues/new), using the `Feature Specification` issue template, which is assigned to yourself, labeled as `enhancement` and of type `feature`. Include an adequate description, feature spec and link to any relevant old TSOPPI code or other documents.
1. In the issue, use the `Create a branch` shortcut to create a new feature branch which should **always** branch off `develop`.
1. Check out your new branch locally and follow this guide for designing a subpackage.
1. Commit your changes often and as logically structured parts. Use [commit message conventions](https://inpred.github.io/24-03_bioinfo_ws/#19). If the changes become extensive, rather split your work into logical parts and commit it to several branches to make the reviewing process easier.
1. Before pushing, ensure that `ruff format --check` is happy with formatting.
1. When you are done with the work or want to get feedback, open a [pull request](https://github.com/InPreD/tsoppy/pulls). Your branches should be `base: develop` and `compare: <your feature branch>`. Assign yourself as assignee and include reviewers that can give you feedback on code quality and functionality.
1. Check that the GitHub Actions tests and lint checks pass.
1. Address all comments from the reviewers and mark them as resolved when you are done. In case of discussion, agree on a solution before implementing the change and resolving the thread. Only when all comments and suggestions have been addressed and resolved, and your changes were approved you may merge your branch into the base branch.

## Recommended packages

The following packages are recommended to be used for the indicated purposes. We are open to discussing any of the following decisions depending on cost and benefit of the switch. If new purposes arise we will expand the list. Prior to suggesting new packages, please do some research on what people recommend and if the suggested package is actually maintained and fairly adopted by the community.

purpose | package
---|---
cli | [typer](https://typer.tiangolo.com/)
linting | [isort](https://pycqa.github.io/isort/), [ruff](https://docs.astral.sh/ruff/)
logging | [logging](https://docs.python.org/3/library/logging.html)
plotting | [plotnine](https://plotnine.org/)
read csv/tsv tables | [polars](https://docs.pola.rs/)
read json/toml/yaml | [msgspec](https://jcristharif.com/msgspec/index.html)
testing | [pytest](https://docs.pytest.org/en/stable/)
vcf | [CyVCF2](https://brentp.github.io/cyvcf2/)
file template engine | [mako](https://www.makotemplates.org/)

The use of different packages for individual cases should be discussed, e.g. in an issue. If you want to argue for adoption of a package globally you can open an issue, create a pull request and submit an [ADR](../decisions/adr-000-template.md) with your reasoning and the predicted consequences. Include relevant reviewers in the PR.

## Repository structure

```txt
.
├── .devcontainer/ -> contains instructions to build and start a development container (https://containers.dev/)
│   ├── devontainer.json
│   └── Dockerfile
├── .github -> github action scripts to perform CI related tasks such as testing, linting and building
├── .gitignore -> list of files to be excluded from git
├── docs/
│   ├── guides/
│   │   └── development.md -> this guide on how to contribute to tsoppy
│   ├── decisions/
│   │   └── <adr document name>.md -> architectural decision record
│   └── references/
│       ├── functions_and_classes.md -> description of how important functions and classes can be used
│       └── publications.md -> references to publications of used bioinfo packages, data sources, etc.
├── src/
│   └── tsoppy/ -> main package for tsoppy containing code for cli
│       ├── __init__.py
│       ├── cli.py
│       └── <subpackage>/ -> package containing a subfunctionality performing a specific task, typically linked to a subcommand
│           ├── __init__.py
│           └── <module>.py
├── tests/ -> unit tests and test data
│   ├── test_data/
│   │   └── <subpackage>_<module>/
│   │       └── <function>/
│   │           └── <test case name>.<file extension>
│   ├── __init__.py
│   └── <subpackage>_<module>_test.py
├── CODEOWNERS -> specifying who is responsible
├── Dockerfile -> build recipe for docker
├── LICENSE -> license that we agreed on in InPreD bioinfo group
├── pyproject.toml -> project configuration, dependencies etc.
└── README.md -> documentation

```

## Designing a subcommand

1. Start by adding a folder to `src/tsoppy` using [snake_case](https://stringcase.org/cases/snake/) to name it. The name should be descriptive but also as short as possible. Any general functions and classes should be added to the existing subpackage `general`.
1. Initialize the folder with a `__init__.py` file.
1. If your subpackage consists of different parts create a module, a `.py` file named using snake_case, for each part. Otherwise, if only a single module is needed just call it `main.py`.
1. Include a short description on top of the file.
1. Any imports of python packages should follow and be sorted with `isort`. Also, add packages that are not installed yet to the `pyproject.toml`, section `[project]`, key `dependencies`.
1. Create a logger below the import section like so: `logger = logging.getLogger(__name__)`.
1. Functions should be named with snake_case. Starting with a capital letter indicates that the function is designed to be used outside of the module, e.g. `Public_function_name(...)`, while prefixing with `_` is for internal helper functions, e.g. `_internal_function(...)`. All input variables and output should be [typed](https://docs.python.org/3/library/typing.html). Include a short description (docstring) under the function definition line. Also provide docstrings/comments to describe individual sections of the function and for parts that are generally more complex.
1. Classes should be named with [PascalCase](https://stringcase.org/cases/pascal/). The class should contain a description and a list of all attributes. It also needs a constructor method `__init__` and potentially a [`__eq__` method](#alternatives-for-assert-value1--value2) for testing. The same guidelines listed for functions should be applied to methods.
1. Import your subpackage to `src/tsoppy/cli.py` like so: `from tsoppy.<subpackage>.<module> import <class or function>`. Subsequently, connect your subpackage to a command like so:

    ```python
    @app.command()
    def <subpackage name>(...):
        # call your function or create your class instance here
    ```

1. Remember to add [unit tests](#unit-testing).
1. In general, make things configurable and avoid hard-coding paths and variables that might be subjected to changes.

## Unit testing

We use pytest for unit testing and some kind of table-driven testing in order to reduce boilerplate code. Unit tests should be placed in `tests/<subpackage>_<module>_test.py`. If test data is necessary add it under `tests/test_data/<subpackage>_<module>/<function>/<test case name>.py`. Cover all edge cases as well as use cases from the different nodes.

Please find an example of a unit test below:

```python
from contextlib import nullcontext # in case of exception testing
from os import path # in case test data is used

from pytest import mark, raises # mark is required to use parametrize making the tests table-driven; raises is for exception testing

from tsoppy.<subpackage>.<module> import (
    <function>
    <class>
) # import the function(s) or class(es) you want to test

# Define path to test data - cannot be absolute due to different paths locally and in CI
test_data_dir = "tests/test_data/<subpackage>_<module>" # only required if test data is used; just to avoid repeating the path

@mark.parametrize(
    "inputs, exception, want", # exception can be skipped if no exceptions are tested
    [
        (
            # here should be a short description of the test case
            (
                "input1",
                path.join(test_data_dir, "<function>/<test_case>.<txt,tsv,csv,json,vcf>")
            ),
            nullcontext(),
            (
                "output1",
                2.0
            )
        ),
        ...
    ]
)
def test_<function>(inputs, exception, want):
    with exception: # if an exception is expected for some cases
        got = <function>(inputs[0], inputs[1])
        # assert that two values are equal is the simplest way to check if the output is as expected but not always adequate
        assert got[0] == want[0]
        assert got[1] == want[1]
```

> [!WARNING]
> Please keep in mind that the example is simplified and you need to adapt the tests to your needs. Start by defining your test cases and expected output and then modify the unit test accordingly.

To avoid repetitive code, structure your tests in a way that you can have one test per function/method and provide all cases to that test. Furthermore, testing high level functions/methods should not include all test cases that were already tested for the low level functions/methods called by these high level functions/methods. For example, a function `read_csv()` has five different test cases, two successful ones and three that fail. If the function `get_data()` calls `read_csv()`, we do not need to test all five cases again but rather only one successful and one that fails.

### Potential exceptions to test for

- `FileNotFoundError`: If your function takes a file path as input.
- `polars.exceptions.NoDataError`: If you are reading a table into a polars dataframe.

### Alternatives for `assert value1 == value2`

- `polars.testing.assert_frame_equal(dataframe1, dataframe2)`: If you are comparing two polars dataframes.
- `__eq__(self, other)`: For classes, we can define a method to enable the `==` comparison:

    ```python
    def __eq__(self, other):
        if not isinstance(other, <class>):
            return False
        if self.<attribute1> != other.<attribute1>:
            return False
        ...
        return self.<attributeN> == other.<attributeN>
    ```

## Documentation

Generally, documentation should be clear and concise without repetitions. Avoid stating what the feature does not do and focus on what it actually does.

Provide documentation for the subcommand that you have developed by adding the subcommand with an overview over the different flags (name, default/required, description) to `docs/references/<subcommand>.md`. Flowcharts should be provided as [mermaid charts](https://mermaid.ai/open-source/intro/). In addition, add any public functions and classes to `docs/references/functions_and_classes.md`. The section should start with a brief description of the function or class and include the required input and output.

## Running `tsoppy` cli

`tsoppy` needs to be reinstalled every time you make changes to the code base which you want to test:

```bash
$ pip install .
```

Here are useful commands if you want to try out `tsoppy`:

```bash
$ tsoppy --help # help text for main command
$ tsoppy version # return version string
$ tsoppy <subcommand> --help # help text for sub command
```

## Error handling and logging

Each module creates a logger below the import section like so: `logger = logging.getLogger(__name__)`.

Use `logger.<level>(...)` to record different events. Avoid using the `logging.<level>(...)` which would not record which module produced the message. Also avoid using `print()` to display errors.

Detailed information on the logging module can be found in the [logging module documentation page](https://docs.python.org/3/library/logging.html).

### Choose the appropriate level

For each event choose between the following levels:
- `logger.debug`: Detailed information used to diagnose a problem. Mainly used during development phase or to diagnose a problem in a specific run.
- `logger.info`: Confirm that steps are completed or that modules are running as expected. Useful to use when you want to confirm that a step has successfully ended.
- `logger.warning`: Indicate that some unexpected event happened but the module is still running as expected.
- `logger.error`: Indicate that the current operation could not be completed due to a more serious problem (e.g.: missing input file).
- `logger.critical`: Indicate that the program itself cannot continue (might not be useful to use in this code base).

### Message content

Try to be precise and name the error, sample ID, file path e.g.:

```python
logger.error(
    f"Combined variant output TSV missing for {self.pair_id}: "
    f"File {self.path} does not exist."
)
```

When possible, state both the value and the expectation:

```python
logger.error(
    f"Expected one data section in samplesheet {samplesheet_path} - got {len(data_sections)}."
)
```
Always include an f-string variable when available.

### Raise and catch error

Choose the exception that describes the problem. Some possible exceptions:

- `FileNotFoundError`: an expected input file is absent, may be recoverable by skipping the item
- `ValueError`: a value of the expected type exists but the content is not acceptable.
- `KeyError`: the structure of a file is wrong (missing section or column)

Errors can be raised the following way:

```python
if not self.path.is_file():
    logger.error(
        f"Small variant genome VCF missing: File {self.path} does not exist."
    )
    raise FileNotFoundError
```

It is possible to catch an exception so the script does not fail. For example, if a CombinedVariantOutputTsv file is missing for a pair ID in the list the script needs to continue for other pair IDs:

```python
for pair_id in workflow_output.pair_id_list:
    try:
        cvo_files.append(CombinedVariantOutputTsv.create(workflow_output, pair_id))
    except FileNotFoundError:
        continue
```

