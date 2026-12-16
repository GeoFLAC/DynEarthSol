# Agent skills for DynEarthSol

Skills are instructions that an AI coding agent loads when a request matches them. They are
optional: an agent without them, or a user who does not ask for them, works as before.

| Skill | What it does |
| --- | --- |
| [`des-guided-setup`](des-guided-setup/SKILL.md) | The user builds a DES case step by step and predicts what each cfg value does; the agent asks, checks the predictions against the run, and explains. Modes: tutor, guided, expert. |

`des-guided-setup` uses the tutoring method of Jane Street's MIT-licensed
[`socratic-tutor`](https://github.com/janestreet/agent_skills/tree/master/socratic-tutor) skill.
A copy is in [`des-guided-setup/third_party/socratic-tutor/`](des-guided-setup/third_party/socratic-tutor/), with its license, so the skill's folder is complete on its own.

## Use

A skill is a folder with a `SKILL.md` in the open [Agent Skills](https://agentskills.io) format,
plain Markdown that any agent reading that format can load, open source or commercial, with a
free or local model or a paid one. Install it by linking its folder where your agent looks for
skills. From the root of this repository:

```sh
# OpenCode (open source; reads ~/.config/opencode/skills/ and, in a project,
# .opencode/skills/, .agents/skills/ and .claude/skills/)
mkdir -p ~/.config/opencode/skills
ln -s "$PWD/skills/des-guided-setup" ~/.config/opencode/skills/des-guided-setup

# Claude Code (reads ~/.claude/skills/ and .claude/skills/ in a project); OpenCode reads
# ~/.claude/skills/ too
mkdir -p ~/.claude/skills
ln -s "$PWD/skills/des-guided-setup" ~/.claude/skills/des-guided-setup

# Antigravity CLI (reads .agents/skills/ in the project, not ~/.claude/skills/); OpenCode
# reads .agents/skills/ too
mkdir -p .agents/skills
ln -s "$PWD/skills/des-guided-setup" .agents/skills/des-guided-setup
```

For other agents, see where they read skills, or point them at
`skills/des-guided-setup/SKILL.md`; `AGENTS.md` does this for agents that read it. Then ask, for
example, "tutor me through setting up the core-complex example".

Tried so far: Claude Code; OpenCode with its built-in free model, which needs no account; and
the Antigravity CLI on Google's free plan. With each free setup, a user went through all six
stages of the core-complex case. On Antigravity's free plan, one full case used about half of
the weekly quota. OpenCode stops shell commands after two minutes, so there the user starts the
full run of stage 6 in their own terminal. Free models made more mistakes in reading the
frames, so a user should question a verdict that looks wrong. Reports from other agents and
models are welcome.

### Without an agent

The walkthroughs and the reading list stand on their own. A student can work through
[`walkthroughs/core-complex.md`](des-guided-setup/walkthroughs/core-complex.md) with DES and the
cfg alone: answer each stage's questions, write down the predictions, run the case and compare
with the Run table.

## Conventions

Everything under `skills/` is plain Markdown under the DES license, or a third-party file under
its own open license, and depends on no single agent or service.

## Files

- `des-guided-setup/SKILL.md`: the modes, the six stages, the rules for checking against DES and
  for citing sources, and the session file.
- `des-guided-setup/reading-list.md`: the background for each stage, with DOIs.
- `des-guided-setup/walkthroughs/`: worked cases, with the questions for each stage, the
  predictions a well-prepared user should make and the values the run gives.
- `des-guided-setup/third_party/socratic-tutor/`: Jane Street's skill, unchanged, and its MIT license.

Additions to the reading list and new walkthroughs come as pull requests; see the top of each
file.
