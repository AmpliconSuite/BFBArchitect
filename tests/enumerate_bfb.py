"""Reference answers for small problems, found by listing every BFB sequence. Does not use the ILP."""
import itertools


def intervals(sequence):
    """The (left, right) segments of each timestep. Consecutive timesteps have opposite signs."""
    blocks = [[abs(s) for s in block] for _, block in itertools.groupby(sequence, key=lambda s: s > 0)]
    return [(min(block), max(block)) for block in blocks]


def flip(sequence):
    return tuple(-s for s in reversed(sequence))


def all_sequences(n, direction, steps):
    """Every sequence of `steps` timesteps: start with all segments, then repeatedly append a flipped suffix."""
    first = tuple(range(1, n + 1))
    frontier, seen = [first if direction > 0 else flip(first)], set()
    while frontier:
        sequence = frontier.pop()
        if sequence in seen or len(intervals(sequence)) > steps:
            continue
        seen.add(sequence)
        frontier += [sequence + flip(sequence[start:]) for start in range(len(sequence))]
    return [list(sequence) for sequence in seen if len(intervals(sequence)) == steps]


def fit(sequence, cn, left, right, multiplicity=1):
    """The ILP objective, counted on the joined copies. Copies alternate direction, so each join is a foldback."""
    joined = []
    for copy in range(multiplicity):
        joined += sequence if copy % 2 == 0 else flip(sequence)
    folds = [a for a, b in zip(joined, joined[1:]) if a == -b]
    total = 0
    for i in range(1, len(cn) + 1):
        total += abs(cn[i - 1] - sum(abs(s) == i for s in joined))
        for observed, count in ((left[i - 1], folds.count(-i)), (right[i - 1], folds.count(i))):
            total += abs(observed - count) + (count if observed == 0 else 0)
    return total


def best_sequences(cn, left, right, direction, multiplicity, steps):
    """The lowest fit and the sequences that reach it, in tie-break order."""
    fits = [(fit(s, cn, left, right, multiplicity), s) for s in all_sequences(len(cn), direction, steps)]
    best = min(value for value, _ in fits)
    return best, sorted((s for value, s in fits if value == best), key=intervals)


def random_problem(rng, max_segments=4, max_steps=6):
    n, multiplicity = rng.randint(1, max_segments), rng.choice((1, 1, 2, 3))
    cn = [rng.randint(1, max_steps * multiplicity) for _ in range(n)]
    left, right = ([rng.choice((0, 0, 0, 1, 2)) for _ in range(n)] for _ in range(2))
    return cn, left, right, rng.choice((1, -n)), multiplicity
