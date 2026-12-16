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

Claude Code reads skills from `~/.claude/skills/` and from `.claude/skills/` in the project. From
the root of this repository:

```sh
mkdir -p ~/.claude/skills
ln -s "$PWD/skills/des-guided-setup" ~/.claude/skills/des-guided-setup
```

Then ask, for example, "tutor me through setting up the core-complex example". Other agents can
be pointed at `skills/des-guided-setup/SKILL.md`; `AGENTS.md` does this for agents that read it.
Only Claude Code has been tried.

## Files

- `des-guided-setup/SKILL.md`: the modes, the six stages, the rules for checking against DES and
  for citing sources, and the session file.
- `des-guided-setup/reading-list.md`: the background for each stage, with DOIs.
- `des-guided-setup/walkthroughs/`: worked cases, with the questions for each stage, the
  predictions a well-prepared user should make and the values the run gives.
- `des-guided-setup/third_party/socratic-tutor/`: Jane Street's skill, unchanged, and its MIT license.

Additions to the reading list and new walkthroughs come as pull requests; see the top of each
file.
