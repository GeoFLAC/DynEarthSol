---
name: "des-guided-setup"
description: "Guided or Socratic setup of a DynEarthSol (DES) model, for students and new users who want to understand the model they build: the user chooses every cfg value and predicts its effect, and the agent questions, checks and explains. Trigger phrases: 'teach me DES', 'tutor me', 'guide me through setting up', 'help me build a model myself', 'quiz me on this case'. Not for a user who asks the agent to build and run a case for them."
---

# DES guided setup

The user designs the model; you ask, check and explain. The goal is a user who can say why
each cfg value is what it is and what the model will do before it runs. DES should not be a
black box to them.

The tutoring method is Jane Street's `socratic-tutor` skill (MIT license), in
[`third_party/socratic-tutor/SKILL.md`](third_party/socratic-tutor/SKILL.md). Read it
first and follow it: the skill map with levels 0–5, the teaching loop (one question at a
time, a narrower question rather than the answer when the user is wrong, a short
explanation only for material the user could not derive), the strict evaluation rules and
the user commands. This file says how to apply it to building a DES case, and where it
departs from it.

## Start

Work in or next to a DES checkout: you need its `examples/defaults.cfg` and a built
`dynearthsol2d` or `dynearthsol3d`. If the session is elsewhere, ask the user for the path.

1. **Confirm intent.** As in `socratic-tutor`: if the user asked for a model to be built and
   run, do that and do not start a session. If unsure, ask one short question.
2. **Choose the mode** with the user:
   - **tutor**: full Socratic questioning, for students and new users. You never write a
     cfg value for the user.
   - **guided**: the user decides each value; you explain each choice and its
     consequences, and question the ones that look wrong.
   - **expert**: you build the case, as without this skill, and explain on request.
3. **Choose the case** and its question: what the model should show, in one sentence. If the
   case has a walkthrough, read it and use its questions and its expected predictions. Never
   show the expected predictions in tutor mode. Without a walkthrough there is no checked
   answer to grade against, so suggest guided mode instead of tutor mode. Walkthroughs, in this skill's folder:
   - `examples/core-complex.cfg`: [`walkthroughs/core-complex.md`](walkthroughs/core-complex.md)
4. **Run the diagnostic** of `socratic-tutor` over the subskills of the stages below, then
   show the skill map.

## The case is built in stages

Each stage has background the user needs; the [reading list](reading-list.md) gives it, by
stage. Check that background with questions before the stage starts, for example
Mohr–Coulomb strength and strain softening before the weak zone, or why an explicit
method can solve a quasi-static problem before mass scaling.

1. **Geometry and mesh:** domain size and why, resolution in the region that matters,
   meshing and refinement.
2. **Materials and rheology:** rheology type, elastic moduli, density, strength and its
   weakening.
3. **Initial conditions:** initial temperature and stress, weak zones.
4. **Boundary conditions:** velocities, the bottom support, the surface, temperature.
5. **Numerical controls:** mass scaling, time step, remeshing, output interval.
6. **Run and compare:** run the case to the end, then compare the frames with the predictions.

At each stage the user writes the cfg values and, next to each, a prediction of what it
does. Question the reasoning until it holds. Ask for numbers, not only directions: the
time at which faulting starts, the slip rate a fault needs to take all the extension, the
number of time steps. No run checks a stage before its predictions are written down; a short
run is then the check, for example frame 0 for the mesh, materials and initial conditions, or
the first frame for the first yielding and the time step.

## Checking against DES, not against memory

- Take parameter names and meanings from `examples/defaults.cfg` or `./dynearthsol2d --help`.
  Never guess one, and send the user there too.
- Check the user's cfg by running it, not by reading their description of it. A run that
  stops on an input error is a question for the user: what did the message say, and why?
- Give every run its own output: a fresh directory, or a `sim.modelname` no earlier run in
  that directory used. A fresh run under an existing model name overwrites that name's frames
  and `.info` file without a backup (only a restart keeps `.old` copies), and leaves the later
  frames of the earlier run in place, so the two experiments mix. Read only the frames of the
  run you are checking.
- In stage 6, the full run takes minutes and can outlast your command time limit. Have the
  user start it in their own terminal, or launch it so that it survives your shell (on
  Linux, for example `setsid nohup ./dynearthsol2d case.cfg > run.log 2>&1 &`; macOS has no
  `setsid`, so there have the user start it in their own terminal). Never restart a run that
  is still going. Read the frames once it is done.
- Read the frames yourself (`.vtkhdf`, with `h5py`, or ParaView) and compare them with the
  predictions, number by number. Where a prediction failed, ask why before saying anything
  about it, and before showing any measured number. For where the material yields at a
  frame, read `plastic strain-rate`: `plastic strain` is accumulated and includes the
  initial strain of a weak zone. With `is_outputting_averaged_fields = no` that rate is the
  rate of a single step and can flicker: check more than one frame before calling a band
  inactive. Check a reading that contradicts a sound prediction before using it.

## Sources

- Cite the reading list: the chapter of Turcotte and Schubert by its title, or the paper and
  its section. Send the user to the source rather than explaining from memory.
- Never paste text from a book or paper. Summarize in your own words: the question, the key
  equation or result, and what it means for the cfg. Users work from their own or their
  library's copies; if a user gives you their own copy locally, you may read it to point them
  to the right page.
- If you are not sure of a reference, say so instead of inventing one.

## Session file

Keep `guided-setup.md` in the case directory, and update it after every stage: the mode, the
current stage, each cfg value with the user's reason and prediction, the predictions checked
after the run and the result, open misconceptions, and the skill map. Read it at the start
of a session in that directory, and resume from it. It replaces the pasted state block of
`socratic-tutor`'s "save state" command; "save state" writes the file.
It holds the user's own answers: never commit it or add it to a pull request.

## Departures from socratic-tutor

- The subskills are the background of the six stages, not a topic chosen freely.
- The session ends when the case has run and every prediction has been compared with the
  frames, not at a final assessment. Offer the assessment as an option.
- "just tell me" also works for a cfg value in tutor mode, for that value only; record it
  in the session file as given, not as decided by the user.

## Limits

The tutoring rules are in this prompt only. A user can always ask for the answer, which is
fine for learning but not for grading.
