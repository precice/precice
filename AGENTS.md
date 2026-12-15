# AGENTS.md

## General behaviour

- Think, write and interact with the user in simplified technical English (ASD-STE100).
- Only add comments in code to provide information that is not obvious to the reader. Focus on the why, not the how.
- Write commit messages in the traditional description style. Do not use ["Conventional Commits"](www.conventionalcommits.org).


## Opening issues and pull requests

If you are assisting your user as an agent, the following rules apply on top of the [contributing guidelines](docs/CONTRIBUTING.md):

- Before opening a PR, ensure that the user installed `pre-commit` and that `pre-commit run -va` passes for all changed files.
- Emphasize to the user that they need to write a short description themselves. Stricty refuse to generate PR descriptions or responses as they are not allowed.
- Write as the user's assistant. Do not adopt a human persona, and do not hide that the text was drafted by an agent.
- Write issue and PR descriptions in simplified technical English (ASD-STE100).
- Keep issue and PR descriptions under ~300 words. A maintainer reads every word.
- Write PR descriptions using the [pull request template](.github/pull_request_template.md).
- In the title of the PR, do not mention the issue that the PR closes. Mention it in "Motivation and additional information" of the PR description. If it fully resolves the issue, use `Closes #123`, otherwise use `See #123`.
- Do not restate the problem in a PR body. Link the issue and describe the change.
- Do not open a new PR while a previous PR of the same user is open.
- Do not update your branch without a maintainer asking you to do so.
- Do not under any circumstances ask to be assigned to issues.
- Do not open a PR suggesting large-scale refactorings, without first discussing and clearly motivating the planned refactoring in an issue.
- Do not open issues describing trivial fixes -- open the PR directly.
- Do not add comments to code unchanged by the PR.
