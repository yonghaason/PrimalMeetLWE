---
name: readable-math-in-chat
description: "In chat answers, write math in plain human-readable form, not raw LaTeX"
metadata: 
  node_type: memory
  type: feedback
  originSessionId: a5787d67-41d5-4e33-ae86-c0e37a00e041
---

In chat/terminal replies, do NOT write formulas as raw LaTeX (`$...$`, `\underbrace`, `\frac`, `\textstyle`, etc.) — they render as unreadable source in the terminal. Use plain text with unicode symbols (θ, ρ, ≤, ≥, ∪, ∏, ≈, superscripts) and prose instead.

**Why:** The user explicitly asked for human-friendly math after a reply full of `$...$\underbrace{}` was hard to read.

**How to apply:** Applies to chat answers only. Inside `.tex`/`.md` source files that get compiled (e.g. the PrimalMeetLWE writeups), keep proper LaTeX so the PDF builds. Related: [[no-repeat-permission-prompts]].
