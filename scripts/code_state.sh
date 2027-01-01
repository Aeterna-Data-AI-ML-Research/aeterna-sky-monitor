# Source this file, then call: code_state FILE [FILE ...]
# Sets code_commit and code_committed, which a run saves with its result.
# Stops when a file differs from the last commit. With ALLOW_UNCOMMITTED=1 the run goes on, and its result says so.
code_state() {
  local changes
  code_commit=$(git rev-parse HEAD 2>/dev/null) || code_commit=unknown
  changes=$(git status --porcelain -- "$@" 2>/dev/null) || changes='This folder is not a Git checkout'
  code_committed=1
  if [[ -n "$changes" ]]; then
    code_committed=0
    if [[ "${ALLOW_UNCOMMITTED:-}" != 1 ]]; then
      # The dashboard shows the last line of a failed scan, so the explanation comes last.
      printf '%s\n' "$changes" >&2
      printf 'The code changed since the last commit, so the result could not name it. Commit first, or set ALLOW_UNCOMMITTED=1 for a trial.\n' >&2
      return 1
    fi
  fi
}
