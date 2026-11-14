# cython: boundscheck=False, wraparound=False, nonecheck=False, initializedcheck=False, cdivision=True
"""Task measurements around the unmodified pinned upstream translocator."""

include "vendor/lefs_cython/simple.pyx"

cdef extern from "stdlib.h":
    void srand48(long int seedval)


def seed_streams(unsigned int seed):
    np.random.seed(seed)
    srand48(<long int>seed)


cdef inline float_t region_gap(float_t x, float_t lo, float_t hi) noexcept:
    if x < lo:
        return lo - x
    if x > hi:
        return x - hi
    return 0


cdef tuple measure_state(
    LEFSimulator sim,
    float_t promoter,
    float_t enhancer_start,
    float_t enhancer_end,
    float_t cutoff,
    int max_loops,
    int_t[::1] rosette_mask,
):
    cdef int n = sim.NLEFs * 2
    cdef int i, j, k, u, v, state, loops, marked, new_loops, new_marked
    cdef int best_loops = 0, best_marked = 0, candidate_marked
    cdef float_t x, gap, candidate, cost, new_cost
    cdef float_t min_p = 1e10, min_e = 1e10, best = cutoff + 1
    cdef float_t distances[5][2][128]
    cdef priority_queue[pair[float_t, int_t]] queue
    cdef pair[float_t, int_t] item
    if n > 128 or max_loops < 1 or max_loops > 4:
        raise ValueError("Measurement supports at most 64 cohesins and 1-4 loops")
    for i in range(sim.NLEFs):
        for j in range(2):
            x = sim.LEFs[i, j]
            gap = abs(x - promoter)
            if gap < min_p:
                min_p = gap
            gap = region_gap(x, enhancer_start, enhancer_end)
            if gap < min_e:
                min_e = gap
    candidate = region_gap(promoter, enhancer_start, enhancer_end)
    if candidate <= cutoff:
        best = candidate
    if min_p > cutoff or min_e > cutoff:
        return float(best), 0, 0
    sim.populate_dijkstra_arrays(0.0, 1)
    for loops in range(max_loops + 1):
        for marked in range(2):
            for i in range(n):
                distances[loops][marked][i] = 1e10
    for i in range(n):
        cost = abs(sim.lefs_pos_flat_sorted[i] - promoter)
        if cost <= cutoff:
            distances[0][0][i] = cost
            queue.push(pair[float_t, int_t](-cost, i))
    while not queue.empty():
        item = queue.top()
        queue.pop()
        cost = -item.first
        state = item.second
        u = state % n
        marked = (state // n) % 2
        loops = state // (2 * n)
        if cost > distances[loops][marked][u] or cost > best:
            continue
        candidate = cost + region_gap(
            sim.lefs_pos_flat_sorted[u], enhancer_start, enhancer_end
        )
        candidate_marked = marked if loops >= 2 else 0
        if candidate <= cutoff:
            if (candidate < best or
                (candidate == best and candidate_marked < best_marked) or
                (candidate == best and candidate_marked == best_marked and loops < best_loops)):
                best = candidate
                best_marked = candidate_marked
                best_loops = loops
        for k in range(3):
            v = sim.lef_neigh_pos[u, k]
            new_loops = loops + (1 if k == 2 else 0)
            if new_loops > max_loops:
                continue
            new_cost = cost + sim.lef_neigh_dist[u, k]
            if new_cost > cutoff or new_cost > best:
                continue
            new_marked = marked
            if k == 2:
                if (rosette_mask[sim.lefs_pos_flat_sorted[u]] or
                    rosette_mask[sim.lefs_pos_flat_sorted[v]]):
                    new_marked = 1
            if new_cost < distances[new_loops][new_marked][v]:
                distances[new_loops][new_marked][v] = new_cost
                state = (new_loops * 2 + new_marked) * n + v
                queue.push(pair[float_t, int_t](-new_cost, state))
    return float(best), best_loops, best_marked


def measure_snapshot(LEFSimulator sim, double promoter, double enhancer_start,
                     double enhancer_end, double cutoff, int_t[::1] rosette_mask,
                     int max_loops=4):
    return measure_state(sim, promoter, enhancer_start, enhancer_end,
                         cutoff, max_loops, rosette_mask)


def measure_block(LEFSimulator sim, int n_steps, double promoter,
                  double enhancer_start, double enhancer_end,
                  thresholds, int_t[::1] rosette_mask):
    cdef int step, threshold, category, loops, marked, j
    cdef float_t distance, cutoff = float(max(thresholds))
    cdef float_t[::1] limits = np.asarray(thresholds, dtype=np.float32)
    cdef int64_t[:, ::1] counts = np.zeros((len(thresholds), 2), dtype=np.int64)
    cdef int64_t[::1] loop_counts = np.zeros(5, dtype=np.int64)
    cdef int64_t[::1] onsets = np.zeros(len(thresholds), dtype=np.int64)
    cdef int64_t[::1] left_lengths = np.zeros(len(thresholds), dtype=np.int64)
    cdef int64_t[::1] right_lengths = np.zeros(len(thresholds), dtype=np.int64)
    cdef int_t[::1] was_on = np.zeros(len(thresholds), dtype=np.int32)
    cdef int_t[::1] still_left = np.ones(len(thresholds), dtype=np.int32)
    for step in range(n_steps):
        sim.unload()
        sim.alternate_legs()
        sim.step()
        distance, loops, marked = measure_state(
            sim, promoter, enhancer_start, enhancer_end, cutoff, 4, rosette_mask
        )
        if distance <= cutoff:
            loop_counts[loops] += 1
        for threshold in range(limits.shape[0]):
            if distance <= limits[threshold]:
                counts[threshold, marked] += 1
                if not was_on[threshold]:
                    onsets[threshold] += 1
                was_on[threshold] = 1
                right_lengths[threshold] += 1
                if still_left[threshold]:
                    left_lengths[threshold] += 1
            else:
                was_on[threshold] = 0
                right_lengths[threshold] = 0
                still_left[threshold] = 0
    return {
        "counts": np.asarray(counts).tolist(),
        "loop_counts_at_max_threshold": np.asarray(loop_counts).tolist(),
        "bridge_onsets_with_block_boundary": np.asarray(onsets).tolist(),
        "left_bridge_lengths": np.asarray(left_lengths).tolist(),
        "right_bridge_lengths": np.asarray(right_lengths).tolist(),
        "n_steps": n_steps,
    }
