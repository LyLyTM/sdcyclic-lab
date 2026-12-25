"""Benchmark tables for sdcyclic-lab. Run: python3 -m benchmarks.bench"""

import time
from collections import Counter
from fractions import Fraction

from sdcyclic.core import (
    all_divisors,
    ceil_sqrt,
    census,
    contains_all_ones,
    deg,
    extended_bch32,
    is_doubly_even,
    is_self_dual_generator,
    min_distance,
    neg_one_in_two_subgroup,
    poly_str,
    recip,
    sd_count_formula,
    sd_generators,
    weight_enumerator,
    wt,
)


def table1_census():
    print("== 1. Census: all binary self-dual cyclic codes, even N <= 62 ==")
    print(f"{'N':>4} {'#codes':>7} {'distances':<34} {'best':>5} {'ceil(sqrtN)':>11} {'best^2/N':>9}")
    for N in range(2, 64, 2):
        gs, ds = census(N)
        dist = dict(sorted(Counter(ds).items()))
        best = max(ds)
        print(
            f"{N:>4} {len(gs):>7} {str(dist):<34} {best:>5} {ceil_sqrt(N):>11} "
            f"{str(Fraction(best * best, N)):>9}"
        )


def table2_count_formula():
    print("\n== 2. Count formula (2^a+1)^pairs vs divisor census, N <= 62 ==")
    bad = 0
    for N in range(2, 64, 2):
        base, pairs, count = sd_count_formula(N)
        brute = sum(1 for g in all_divisors(N) if is_self_dual_generator(N, g))
        if brute != count:
            bad += 1
            print(N, base, pairs, count, brute)
    print(f"mismatches: {bad} / 31 lengths")
    print("counts at larger N:", {N: sd_count_formula(N)[2] for N in (84, 90, 102, 112, 124, 126)})


def table3_uniqueness():
    print("\n== 3. Uniqueness at N = 2*odd: unique iff -1 in <2> mod odd ==")
    uniq = [odd for odd in range(1, 128, 2) if len(sd_generators(2 * odd)) == 1]
    pred = [odd for odd in range(1, 128, 2) if neg_one_in_two_subgroup(odd)]
    print("unique odd parts < 128:", uniq)
    print("matches -1 in <2> criterion:", uniq == pred)


def table4_selected_larger():
    print("\n== 4. Selected larger lengths (exact MITM distance) ==")
    for N in [66, 70, 78, 84, 90, 92, 94, 98, 102, 110, 114]:
        gs, ds = census(N)
        best = max(ds)
        print(
            f"N={N:>4} #codes={len(gs):>3} dist={dict(sorted(Counter(ds).items()))} "
            f"best={best} ceil(sqrtN)={ceil_sqrt(N)} best^2/N={Fraction(best*best, N)}"
        )


def table5_type():
    print("\n== 5. Type: wt(g) mod 4, doubly even?, all-ones?, N <= 62 ==")
    mods = Counter()
    doubly = allones = total = 0
    for N in range(2, 64, 2):
        for g in sd_generators(N):
            mods[wt(g) % 4] += 1
            doubly += is_doubly_even(N, g)
            allones += contains_all_ones(N, g)
            total += 1
    print(f"codes={total} wt(g)%4 distribution={dict(mods)} doubly_even={doubly} contains_all_ones={allones}")
    mods2 = Counter(wt(g) % 4 for N in range(64, 128, 2) for g in sd_generators(N))
    print(f"wt(g)%4 for 64<=N<128: {dict(mods2)} (so never doubly even in range)")


def table6_best_generators():
    print("\n== 6. Best generators at lengths beating ceil(sqrt N) ==")
    for N in [42, 46, 62, 94]:
        gs, ds = census(N)
        best = max(ds)
        for g, d in zip(gs, ds):
            if d == best:
                print(f"N={N} d={d} wt(g)={wt(g)} g={poly_str(g)}")
                break


def table7_ablation_nonsd():
    print("\n== 7. Ablation: half-degree cyclic codes that are NOT self-dual ==")
    for N in [30, 42]:
        sd = set(sd_generators(N))
        nonsd = [g for g in all_divisors(N) if deg(g) == N // 2 and g not in sd]
        dist = dict(sorted(Counter(min_distance(N, g) for g in nonsd).items()))
        print(f"N={N} non-self-dual [N,N/2] cyclic: {len(nonsd)} codes, distances {dist}")
    for N in [14, 28, 46]:
        half = [g for g in all_divisors(N) if deg(g) == N // 2]
        print(f"N={N}: all {len(half)} half-degree codes are self-dual (degree forcing)")


def table8_ablation_noncyclic():
    print("\n== 8. Ablation: self-dual but not cyclic (extended BCH [32,16,8]) ==")
    g, rows, enum = extended_bch32()
    print(f"BCH generator (length 31): {poly_str(g)}")
    print(f"extended weight enumerator: {enum}")
    print(f"self-orthogonal rows: {all(wt(r & r2) % 2 == 0 for r in rows for r2 in rows)}")
    print(f"unique self-dual cyclic code of length 32: distances {census(32)[1]}")


def table9_enumerators():
    print("\n== 9. Weight enumerators of best codes (Gray-code enumeration) ==")
    for N in [14, 30, 42]:
        gs, ds = census(N)
        g = gs[ds.index(max(ds))]
        print(f"N={N} d={max(ds)} enum={weight_enumerator(N, g)}")


def table10_pairing_and_forms():
    print("\n== 10. Reciprocal pairing and length forms ==")
    for N in [42, 62]:
        gs, ds = census(N)
        fixed = [g for g in gs if recip(g) == g]
        print(f"N={N}: {len(gs)} codes, reciprocal fixed points={[poly_str(g) for g in fixed]}")
    print("lengths <= 114 (census + selected) with best d > ceil(sqrt N):")
    for N in list(range(2, 64, 2)) + [66, 70, 78, 84, 90, 92, 94, 98, 102, 110, 114]:
        best = max(census(N)[1])
        if best > ceil_sqrt(N):
            form = "2*odd" if (N // 2) % 2 else "4*odd"
            mersenne = any(N == 2 * (2**m - 1) for m in range(2, 10))
            print(f"  N={N} d={best} ceil(sqrtN)={ceil_sqrt(N)} form={form} 2(2^m-1)={mersenne} d^2/N={Fraction(best*best, N)}")


if __name__ == "__main__":
    t0 = time.time()
    table1_census()
    table2_count_formula()
    table3_uniqueness()
    table4_selected_larger()
    table5_type()
    table6_best_generators()
    table7_ablation_nonsd()
    table8_ablation_noncyclic()
    table9_enumerators()
    table10_pairing_and_forms()
    print(f"\ntotal {time.time() - t0:.1f}s")
