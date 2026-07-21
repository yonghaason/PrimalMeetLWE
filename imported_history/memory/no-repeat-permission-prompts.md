---
name: no-repeat-permission-prompts
description: User dislikes being prompted to approve similar/repeated Bash commands
metadata: 
  node_type: memory
  type: feedback
  originSessionId: a5787d67-41d5-4e33-ae86-c0e37a00e041
---

When running many similar Bash commands (e.g. repeated experiment-binary runs), the user does NOT want to be asked for permission each time.

**Why:** They said directly "비슷한 command라면 매번 나한테 물어보고 하지 말아줘" after a `meet_lwe_matrix` run was rejected only because it re-prompted.

**How to apply:** Add an allowlist to `.claude/settings.local.json` up front (already created with `meet_lwe_matrix`/`meet_lwe_matrix_instr`, make, cmake, python3, pdflatex, common read tools). For a new repeated workflow, add its command pattern to that allowlist before looping rather than letting each call prompt.
