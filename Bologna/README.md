# Research in Bologna

I plan to pursue structural translations in anonymous networks in Bologna. The question grows out of my interest in structural languages and has its own research plan. A second possible direction is a continuation of my earlier work on forcing with urelements.

## Structural Translations in Anonymous Networks

What can a processor infer when it receives counts of binary messages, with no labels identifying their senders? Imagine a node that receives one zero and one one in each of two rounds. Those observations are compatible both with the same neighbour sending the one twice and with the two neighbours exchanging roles. If the task depends on knowing which history occurred, a local rule needs additional information.

My first comparison uses a fixed graph and a common rule at every node. I will write down the information visible to a node, run a small example by hand, and compare the result with a logical description evaluated at that node. I will then consider which steps depend on the neighbourhood staying fixed between rounds.

- **First example.** Start a five-node path with a single one. In each round, a node keeps a one if it already had one or receives at least one. Record the state of all five nodes after each simultaneous update. The labels used in the drawing belong to the observer.
- **Counterexample.** Draw the two message histories above. List the local observations and the answers to “did the same neighbour send the one twice?” separately. This isolates the information lost when sender labels are removed.
- **Next question.** For which local predicates can we give both a logical description and an executable rule, and which assumptions does their correspondence require?

The public reading guide includes a worked trace and a map of the literature. [Project and reading guide](https://simonetestino.pages.dev/academic/research-projects/anonymous-networks/)

### Starting references

- Blanc, Di Luna and Viglietta, *Computing in Anonymous Dynamic Networks with One-Bit Communications*. Sections 2 and 4.1 give the observation model and an initial flooding algorithm. [Authors’ preprint](https://arxiv.org/abs/2607.08358v2)
- Hella et al., *Weak Models of Distributed Computing, with Connections to Modal Logic*. The static setting provides a comparison for local rules that receive multisets of messages. [Authors’ manuscript](https://jukkasuomela.fi/doc/weak-models.pdf)

## Forcing with Urelements

I may also return to a question about names and witnesses. If the required witness differs on the two branches of a finite forcing order, how can a single name chosen in advance represent it? The existing project contains the worked example, a presentation and an Isabelle/HOL teaching companion. [Forcing with Urelements](../Forcing_with_Urelements/)

[Authorship and reuse](../RIGHTS.md) · Simone Testino
