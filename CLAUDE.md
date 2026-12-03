# Rules for Claude Code sessions in this repository

## Never delete files or directories

- Scripts must not delete files or directories. No `rm`, `rmdir`,
  `find -delete`, `unlink`, `rm -rf` in a `trap`, `make clean`, or any other
  command that removes files, in any script, Makefile recipe or job file you
  write or change.
- Do not run `rm` or `rmdir` yourself either.
- Scripts write only into a new directory: a timestamped default, or one the
  caller names, which must not exist or must be empty. If the directory
  already has files in it, stop with an error rather than clean it.
- Do not overwrite existing outputs; write new ones next to them.
- Leaving old builds and results is fine: removing them is the user's
  decision.
