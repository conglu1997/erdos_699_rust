use std::collections::HashSet;
use std::sync::OnceLock;
use std::time::Instant;

use serde::Serialize;

/// Divisibility strategy (Lucas digit test or Legendre valuations).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Strategy {
    Lucas,
    Legendre,
}

impl Strategy {
    pub fn as_str(self) -> &'static str {
        match self {
            Strategy::Lucas => "lucas",
            Strategy::Legendre => "legendre",
        }
    }
}

/// Mode for collecting near misses where weak holds but strong fails.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum NearMissMode {
    None,
    All,
    Count,
}

impl NearMissMode {
    fn collect_counts(self) -> bool {
        !matches!(self, NearMissMode::None)
    }

    fn collect_samples(self) -> bool {
        matches!(self, NearMissMode::All)
    }
}

/// Pair (i, j) metadata for a row.
#[derive(Clone, Debug, PartialEq, Eq, Serialize)]
pub struct PairRecord {
    pub i: u32,
    pub j: u32,
    #[serde(default)]
    pub shared_primes_geq_i: Vec<u32>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub gcd_factorization: Vec<PrimePower>,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize)]
pub struct PrimePower {
    pub p: u32,
    pub exp: u32,
}

/// Result for scanning a single row n.
#[derive(Debug, Serialize)]
pub struct RowResult {
    pub n: u32,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub weak_counterexample: Option<PairRecord>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub near_misses: Vec<PairRecord>,
    #[serde(default, skip_serializing_if = "is_zero")]
    pub near_miss_count: usize,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub min_shared_prime: Option<u32>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub max_shared_prime: Option<u32>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub stage_timings: Option<StageTimings>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub diagnostics: Option<RowDiagnostics>,
}

fn is_zero(v: &usize) -> bool {
    *v == 0
}

/// Configuration for scanning.
#[derive(Clone, Debug)]
pub struct ScanConfig {
    pub near_miss_mode: NearMissMode,
    pub collect_shared: bool,
    /// Largest prime to store as a dense bitmap; larger primes use interval representations.
    pub max_bitmap_prime: u32,
    pub strategy: Strategy,
    /// When true, capture coarse-grained stage timings inside `scan_row`.
    pub profile_stages: bool,
    /// When true, capture per-row diagnostics used for profiling slow rows.
    pub collect_row_metrics: bool,
}

impl Default for ScanConfig {
    fn default() -> Self {
        Self {
            near_miss_mode: NearMissMode::All,
            collect_shared: true,
            max_bitmap_prime: 2_000,
            strategy: Strategy::Lucas,
            profile_stages: false,
            collect_row_metrics: false,
        }
    }
}

#[derive(Clone, Debug, Serialize, PartialEq, Eq)]
pub struct StageTimings {
    pub support_build_micros: u64,
    pub weak_scan_micros: u64,
    pub near_miss_micros: u64,
}

#[derive(Clone, Debug, Serialize, PartialEq, Eq)]
pub struct RowDiagnostics {
    pub gap: u32,
    pub i_limit: u32,
    pub primes_in_play: usize,
    pub bitmap_supports: usize,
    pub interval_supports: usize,
    pub or_words_touched: u64,
}

/// Prime sieve to `limit` (inclusive).
pub fn primes_up_to(limit: u32) -> Vec<u32> {
    if limit < 2 {
        return Vec::new();
    }
    let mut sieve = vec![true; (limit + 1) as usize];
    sieve[0] = false;
    sieve[1] = false;
    let max_p = (limit as f64).sqrt() as u32;
    for p in 2..=max_p {
        if sieve[p as usize] {
            let mut multiple = p * p;
            while multiple <= limit {
                sieve[multiple as usize] = false;
                multiple += p;
            }
        }
    }
    sieve
        .iter()
        .enumerate()
        .filter_map(|(idx, is_prime)| if *is_prime { Some(idx as u32) } else { None })
        .collect()
}

/// Smallest-prime-factor table up to `limit` (inclusive).
pub fn smallest_prime_factors(limit: u32) -> Vec<u32> {
    let mut spf = vec![0u32; (limit + 1) as usize];
    if limit < 2 {
        return spf;
    }
    for p in 2..=limit {
        if spf[p as usize] == 0 {
            spf[p as usize] = p;
            if let Some(pp) = p.checked_mul(p) {
                if pp > limit {
                    continue;
                }
                let mut multiple = pp;
                while multiple <= limit {
                    if spf[multiple as usize] == 0 {
                        spf[multiple as usize] = p;
                    }
                    multiple += p;
                }
            }
        }
    }
    spf
}

fn prev_prime_table(limit: u32, primes: &[u32]) -> Vec<u32> {
    let mut table = vec![0u32; (limit + 1) as usize];
    let mut last = 0u32;
    let mut idx = 0usize;
    for n in 0..=limit {
        while idx < primes.len() && primes[idx] <= n {
            last = primes[idx];
            idx += 1;
        }
        table[n as usize] = last;
    }
    table
}

#[derive(Clone, Debug)]
pub struct PrimeTables {
    primes: Vec<u32>,
    spf: Vec<u32>,
    prev_prime: Vec<u32>,
}

impl PrimeTables {
    pub fn up_to(limit: u32) -> Self {
        let primes = primes_up_to(limit);
        let spf = smallest_prime_factors(limit);
        let prev_prime = prev_prime_table(limit, &primes);
        Self {
            primes,
            spf,
            prev_prime,
        }
    }

    pub fn primes(&self) -> &[u32] {
        &self.primes
    }

    pub fn spf(&self) -> &[u32] {
        &self.spf
    }

    pub fn prev_prime(&self, n: u32) -> u32 {
        self.prev_prime[n as usize]
    }

    pub fn limit(&self) -> u32 {
        self.spf.len().checked_sub(1).unwrap_or(0) as u32
    }
}

/// Lucas digit test: returns true when `p` divides `binom(n, k)`.
fn lucas_divides(n: u32, k: u32, p: u32) -> bool {
    let mut nn = n;
    let mut kk = k;
    while nn > 0 || kk > 0 {
        if kk % p > nn % p {
            return true;
        }
        nn /= p;
        kk /= p;
    }
    false
}

fn bitset_len(max_i: u32) -> usize {
    ((max_i as usize) + 63) / 64
}

fn legendre_valuation(mut n: u32, p: u32) -> u32 {
    let mut total = 0;
    while n > 0 {
        n /= p;
        total += n;
    }
    total
}

fn legendre_divides(n: u32, k: u32, p: u32) -> bool {
    let exp = legendre_valuation(n, p) as i64
        - legendre_valuation(k, p) as i64
        - legendre_valuation(n - k, p) as i64;
    exp > 0
}

/// Bits encode index `k` at position `k - 1`.
fn set_bit(bits: &mut [u64], idx: u32) {
    debug_assert!(idx >= 1);
    let pos = (idx - 1) as usize;
    bits[pos / 64] |= 1u64 << (pos % 64);
}

fn clear_bit(bits: &mut [u64], idx: u32) {
    debug_assert!(idx >= 1);
    let pos = (idx - 1) as usize;
    bits[pos / 64] &= !(1u64 << (pos % 64));
}

fn is_set(bits: &[u64], idx: u32) -> bool {
    debug_assert!(idx >= 1);
    let pos = (idx - 1) as usize;
    (bits[pos / 64] >> (pos % 64)) & 1 == 1
}

fn set_range(bits: &mut [u64], start: u32, end: u32) {
    if start > end {
        return;
    }
    debug_assert!(start >= 1);
    let start_bit = (start - 1) as usize;
    let end_bit = (end - 1) as usize;
    let start_word = start_bit / 64;
    let end_word = end_bit / 64;
    if start_word == end_word {
        let mask = range_mask(start_bit % 64, end_bit % 64);
        bits[start_word] |= mask;
        return;
    }
    let first_mask = !0u64 << (start_bit % 64);
    bits[start_word] |= first_mask;
    for word in (start_word + 1)..end_word {
        bits[word] = !0u64;
    }
    let tail_mask = !0u64 >> (63 - (end_bit % 64));
    bits[end_word] |= tail_mask;
}

fn range_mask(start_in_word: usize, end_in_word: usize) -> u64 {
    let left = !0u64 << start_in_word;
    let right = !0u64 >> (63 - end_in_word);
    left & right
}

fn word_mask(word_idx: usize, last_word_idx: usize, max_i: u32) -> u64 {
    if word_idx < last_word_idx {
        !0u64
    } else {
        let tail_bit = ((max_i - 1) % 64) as usize;
        !0u64 >> (63 - tail_bit)
    }
}

fn count_unset(bits: &[u64], start: u32, max_i: u32) -> usize {
    if start > max_i {
        return 0;
    }
    let start_pos = (start - 1) as usize;
    let mut word_idx = start_pos / 64;
    let bit_offset = start_pos % 64;
    let last_word_idx = ((max_i - 1) as usize) / 64;
    let mut count: usize = 0;

    let mut word = (!bits[word_idx]) & word_mask(word_idx, last_word_idx, max_i);
    word &= !0u64 << bit_offset;
    count += word.count_ones() as usize;
    word_idx += 1;

    while word_idx <= last_word_idx {
        word = (!bits[word_idx]) & word_mask(word_idx, last_word_idx, max_i);
        count += word.count_ones() as usize;
        word_idx += 1;
    }
    count
}

fn sample_unset(bits: &[u64], start: u32, max_i: u32, limit: usize) -> Vec<u32> {
    if limit == 0 || start > max_i {
        return Vec::new();
    }
    let mut found = Vec::with_capacity(limit.min((max_i - start + 1) as usize));
    let start_pos = (start - 1) as usize;
    let mut word_idx = start_pos / 64;
    let mut bit_offset = start_pos % 64;
    let last_word_idx = ((max_i - 1) as usize) / 64;

    while word_idx <= last_word_idx && found.len() < limit {
        let mut word = (!bits[word_idx]) & word_mask(word_idx, last_word_idx, max_i);
        word &= !0u64 << bit_offset;
        while word != 0 && found.len() < limit {
            let tz = word.trailing_zeros() as usize;
            let bit_idx = word_idx * 64 + tz + 1;
            found.push(bit_idx as u32);
            word &= word - 1;
        }
        word_idx += 1;
        bit_offset = 0;
    }
    found
}

#[derive(Clone, Debug)]
struct BitmapSupport {
    bits: Vec<u64>,
    max_i: u32,
    intervals: OnceLock<Vec<(u32, u32)>>,
}

impl BitmapSupport {
    fn new(bits: Vec<u64>, max_i: u32) -> Self {
        Self {
            bits,
            max_i,
            intervals: OnceLock::new(),
        }
    }

    fn contains(&self, k: u32) -> bool {
        is_set(&self.bits, k)
    }

    fn bits(&self) -> &[u64] {
        &self.bits
    }

    fn intervals(&self) -> &[(u32, u32)] {
        self.intervals
            .get_or_init(|| bitmap_to_intervals(&self.bits, self.max_i))
    }
}

#[derive(Clone, Debug)]
enum Support {
    Bitmap(BitmapSupport),
    Intervals(Vec<(u32, u32)>),
}

impl Support {
    fn contains(&self, k: u32) -> bool {
        match self {
            Support::Bitmap(bitmap) => bitmap.contains(k),
            Support::Intervals(ints) => {
                if ints.is_empty() {
                    return false;
                }
                let mut lo = 0usize;
                let mut hi = ints.len();
                while lo < hi {
                    let mid = (lo + hi) / 2;
                    if ints[mid].0 <= k {
                        lo = mid + 1;
                    } else {
                        hi = mid;
                    }
                }
                if lo == 0 {
                    return false;
                }
                let (s, e) = ints[lo - 1];
                s <= k && k <= e
            }
        }
    }

    fn intervals(&self) -> &[(u32, u32)] {
        match self {
            Support::Bitmap(bitmap) => bitmap.intervals(),
            Support::Intervals(ints) => ints.as_slice(),
        }
    }

    fn or_into_with_stats(&self, coverage: &mut [u64], words_touched: &mut u64) {
        match self {
            Support::Bitmap(bitmap) => {
                let bits = bitmap.bits();
                let touched = coverage.len().min(bits.len()) as u64;
                *words_touched += touched;
                for (dst, src) in coverage.iter_mut().zip(bits.iter()) {
                    *dst |= *src;
                }
            }
            Support::Intervals(ints) => {
                for (start, end) in ints {
                    if start > end {
                        continue;
                    }
                    let start_word = ((start - 1) / 64) as usize;
                    let end_word = ((end - 1) / 64) as usize;
                    *words_touched += (end_word.saturating_sub(start_word) + 1) as u64;
                    set_range(coverage, *start, *end);
                }
            }
        }
    }

    fn or_into(&self, coverage: &mut [u64]) {
        match self {
            Support::Bitmap(bitmap) => {
                for (dst, src) in coverage.iter_mut().zip(bitmap.bits().iter()) {
                    *dst |= *src;
                }
            }
            Support::Intervals(ints) => {
                for (start, end) in ints {
                    set_range(coverage, *start, *end);
                }
            }
        }
    }
}

fn merge_intervals(ints: &mut Vec<(u32, u32)>) {
    if ints.is_empty() {
        return;
    }
    ints.sort_unstable_by_key(|x| x.0);
    let mut merged: Vec<(u32, u32)> = Vec::with_capacity(ints.len());
    let mut current = ints[0];
    for &(s, e) in ints.iter().skip(1) {
        if s <= current.1 + 1 {
            current.1 = current.1.max(e);
        } else {
            merged.push(current);
            current = (s, e);
        }
    }
    merged.push(current);
    *ints = merged;
}

fn bitmap_to_intervals(bits: &[u64], max_i: u32) -> Vec<(u32, u32)> {
    let mut intervals = Vec::new();
    let mut idx = 1u32;
    while idx <= max_i {
        if is_set(bits, idx) {
            let start = idx;
            while idx <= max_i && is_set(bits, idx) {
                idx += 1;
            }
            intervals.push((start, idx - 1));
        } else {
            idx += 1;
        }
    }
    intervals
}

fn bitmap_support(bits: Vec<u64>, max_i: u32) -> Support {
    Support::Bitmap(BitmapSupport::new(bits, max_i))
}

fn merge_sorted_union(
    existing: &[(u32, u32)],
    additions: &[(u32, u32)],
    out: &mut Vec<(u32, u32)>,
) {
    out.clear();
    out.reserve(existing.len() + additions.len());
    let mut i = 0usize;
    let mut j = 0usize;
    let push_interval = |interval: (u32, u32), out: &mut Vec<(u32, u32)>| {
        if let Some((_, ref mut end)) = out.last_mut() {
            if interval.0 <= *end + 1 {
                *end = (*end).max(interval.1);
                return;
            }
        }
        out.push(interval);
    };

    while i < existing.len() && j < additions.len() {
        let next = if existing[i].0 <= additions[j].0 {
            let val = existing[i];
            i += 1;
            val
        } else {
            let val = additions[j];
            j += 1;
            val
        };
        push_interval(next, out);
    }
    while i < existing.len() {
        let val = existing[i];
        i += 1;
        push_interval(val, out);
    }
    while j < additions.len() {
        let val = additions[j];
        j += 1;
        push_interval(val, out);
    }
}

fn first_gap_in_coverage(coverage: &[(u32, u32)], start: u32, max_i: u32) -> Option<u32> {
    if start > max_i {
        return None;
    }
    let mut cursor = start;
    for &(s, e) in coverage.iter() {
        if e < cursor {
            continue;
        }
        if s > cursor {
            return Some(cursor);
        }
        cursor = e.saturating_add(1);
        if cursor > max_i {
            return None;
        }
    }
    if cursor <= max_i {
        Some(cursor)
    } else {
        None
    }
}

fn support_for_prime_with_strategy(
    n: u32,
    p: u32,
    max_i: u32,
    max_bitmap_prime: u32,
    strategy: Strategy,
) -> Support {
    if p > n {
        return Support::Intervals(Vec::new());
    }
    if strategy == Strategy::Lucas {
        if p > n / 2 {
            let start = (n - p + 1).max(1);
            let end = max_i;
            return Support::Intervals(vec![(start, end)]);
        }
        if p > n / 3 {
            return Support::Intervals(two_digit_intervals(n, p, max_i));
        }
        if p <= max_bitmap_prime {
            return bitmap_support(build_lucas_bitmap_support(n, p, max_i), max_i);
        }
        return Support::Intervals(lucas_intervals_via_digits(n, p, max_i));
    }
    // Legendre fallback: dense bitmap using valuation-based divisibility.
    bitmap_support(build_legendre_bitmap_support(n, p, max_i), max_i)
}

fn base_p_digits(mut n: u32, p: u32) -> Vec<u32> {
    let mut digits = Vec::new();
    if n == 0 {
        digits.push(0);
        return digits;
    }
    while n > 0 {
        digits.push(n % p);
        n /= p;
    }
    digits
}

fn for_each_lucas_nondivisible(n: u32, p: u32, max_i: u32, mut visit: impl FnMut(u32)) {
    let digits = base_p_digits(n, p);
    fn dfs(
        idx: usize,
        digits: &[u32],
        p: u32,
        pow: u64,
        current: u64,
        max_i: u32,
        visit: &mut impl FnMut(u32),
    ) {
        if current as u32 > max_i {
            return;
        }
        if idx == digits.len() {
            if current > 0 {
                visit(current as u32);
            }
            return;
        }
        let max_digit = digits[idx];
        let next_pow = pow * p as u64;
        for d in 0..=max_digit {
            let next = current + (d as u64) * pow;
            if next as u32 > max_i {
                break;
            }
            dfs(idx + 1, digits, p, next_pow, next, max_i, visit);
        }
    }
    dfs(0, &digits, p, 1, 0, max_i, &mut visit);
}

fn lucas_intervals_via_digits(n: u32, p: u32, max_i: u32) -> Vec<(u32, u32)> {
    let mut holes = Vec::new();
    for_each_lucas_nondivisible(n, p, max_i, |k| holes.push(k));
    holes.sort_unstable();

    let mut intervals = Vec::new();
    let mut start = 1;
    for k in holes {
        if k < start || k > max_i {
            continue;
        }
        if start <= k.saturating_sub(1) {
            intervals.push((start, k - 1));
        }
        start = k.saturating_add(1);
        if start > max_i {
            break;
        }
    }
    if start <= max_i {
        intervals.push((start, max_i));
    }
    intervals
}

fn lucas_bitmap_support(n: u32, p: u32, max_i: u32) -> Vec<u64> {
    let mut bits = vec![!0u64; bitset_len(max_i)];
    let last_idx = bits.len().saturating_sub(1);
    if let Some(last) = bits.last_mut() {
        *last &= word_mask(last_idx, last_idx, max_i);
    }
    for_each_lucas_nondivisible(n, p, max_i, |k| clear_bit(&mut bits, k));
    bits
}

fn build_lucas_bitmap_support(n: u32, p: u32, max_i: u32) -> Vec<u64> {
    lucas_bitmap_support(n, p, max_i)
}

fn build_legendre_bitmap_support(n: u32, p: u32, max_i: u32) -> Vec<u64> {
    let mut bits = vec![0u64; bitset_len(max_i)];
    for k in 1..=max_i {
        if legendre_divides(n, k, p) {
            set_bit(&mut bits, k);
        }
    }
    bits
}

#[allow(dead_code)]
fn scan_intervals(n: u32, p: u32, max_i: u32) -> Vec<(u32, u32)> {
    let mut intervals: Vec<(u32, u32)> = Vec::new();
    let mut current: Option<(u32, u32)> = None;
    for k in 1..=max_i {
        let divides = lucas_divides(n, k, p);
        match (divides, current) {
            (true, None) => current = Some((k, k)),
            (true, Some((s, _))) => current = Some((s, k)),
            (false, Some((s, e))) => {
                intervals.push((s, e));
                current = None;
            }
            (false, None) => {}
        }
    }
    if let Some(interval) = current {
        intervals.push(interval);
    }
    merge_intervals(&mut intervals);
    intervals
}

fn two_digit_intervals(n: u32, p: u32, max_i: u32) -> Vec<(u32, u32)> {
    let n0 = n % p;
    let n1 = (n / p) % p;
    let mut intervals: Vec<(u32, u32)> = Vec::new();
    let upper = max_i;

    let full_blocks_start = (n1 + 1) * p;
    if full_blocks_start <= upper {
        intervals.push((full_blocks_start, upper));
    }

    let boundary_start = n1 * p + n0 + 1;
    let boundary_end = ((n1 + 1) * p - 1).min(upper);
    if boundary_start <= boundary_end {
        intervals.push((boundary_start, boundary_end));
    }

    if n1 > 0 && n0 + 1 < p {
        let tail_start = n0 + 1;
        for k1 in 0..n1 {
            let start = k1 * p + tail_start;
            let end = (k1 * p + p - 1).min(upper);
            if start <= end {
                intervals.push((start, end));
            }
        }
    }

    merge_intervals(&mut intervals);
    intervals
}

fn build_row_diagnostics(
    gap: u32,
    i_limit: u32,
    primes: &[u32],
    supports: &[Support],
    or_words_touched: u64,
) -> RowDiagnostics {
    let primes_in_play = primes.len();
    let (bitmap_supports, interval_supports) = supports.iter().fold(
        (0usize, 0usize),
        |(bitmap, interval), support| match support {
            Support::Bitmap(_) => (bitmap + 1, interval),
            Support::Intervals(_) => (bitmap, interval + 1),
        },
    );
    RowDiagnostics {
        gap,
        i_limit,
        primes_in_play,
        bitmap_supports,
        interval_supports,
        or_words_touched,
    }
}

fn shared_primes_for_pair(
    supports: &[Support],
    primes: &[u32],
    i: u32,
    j: u32,
    min_prime: u32,
) -> Vec<u32> {
    let mut shared = Vec::new();
    for (support, &p) in supports.iter().zip(primes.iter()) {
        if p < min_prime {
            continue;
        }
        if support.contains(i) && support.contains(j) {
            shared.push(p);
        }
    }
    shared.sort_unstable();
    shared
}

fn binom_valuation(n: u32, k: u32, p: u32) -> u32 {
    let exp = legendre_valuation(n, p) as i64
        - legendre_valuation(k, p) as i64
        - legendre_valuation(n - k, p) as i64;
    debug_assert!(
        exp >= 0,
        "negative valuation for p={p}, n={n}, k={k}: {exp}"
    );
    exp as u32
}

fn gcd_factorization_for_pair(
    n: u32,
    i: u32,
    j: u32,
    supports: &[Support],
    primes: &[u32],
) -> Vec<PrimePower> {
    let mut factors = Vec::new();
    for (support, &p) in supports.iter().zip(primes.iter()) {
        if !support.contains(i) || !support.contains(j) {
            continue;
        }
        let exp = binom_valuation(n, i, p).min(binom_valuation(n, j, p));
        if exp > 0 {
            factors.push(PrimePower { p, exp });
        }
    }
    factors.sort_by_key(|pp| pp.p);
    factors
}

fn build_pair_record(
    n: u32,
    i: u32,
    j: u32,
    supports: &[Support],
    primes: &[u32],
    collect_shared: bool,
) -> PairRecord {
    let shared = if collect_shared {
        shared_primes_for_pair(supports, primes, i, j, i)
    } else {
        Vec::new()
    };
    let gcd_factorization = gcd_factorization_for_pair(n, i, j, supports, primes);
    PairRecord {
        i,
        j,
        shared_primes_geq_i: if collect_shared { shared } else { Vec::new() },
        gcd_factorization,
    }
}

fn add_prime_support(
    n: u32,
    p: u32,
    max_i: u32,
    config: &ScanConfig,
    primes_seen: &mut HashSet<u32>,
    primes: &mut Vec<u32>,
    supports: &mut Vec<Support>,
    support_build_micros: &mut u64,
) {
    if !primes_seen.insert(p) {
        return;
    }
    let t0 = config.profile_stages.then_some(Instant::now());
    let support =
        support_for_prime_with_strategy(n, p, max_i, config.max_bitmap_prime, config.strategy);
    if let Some(start) = t0 {
        *support_build_micros += start.elapsed().as_micros() as u64;
    }
    primes.push(p);
    supports.push(support);
}

fn absorb_tail_factors(
    value: u32,
    n: u32,
    max_i: u32,
    spf: &[u32],
    config: &ScanConfig,
    primes_seen: &mut HashSet<u32>,
    primes: &mut Vec<u32>,
    supports: &mut Vec<Support>,
    support_build_micros: &mut u64,
) {
    let mut x = value;
    while x > 1 {
        let mut p = spf[x as usize];
        if p == 0 {
            p = x;
        }
        add_prime_support(
            n,
            p,
            max_i,
            config,
            primes_seen,
            primes,
            supports,
            support_build_micros,
        );
        while x % p == 0 {
            x /= p;
        }
    }
}

/// Scan a single n using cached prime tables (primes, SPF, prev_prime).
pub fn scan_row(n: u32, tables: &PrimeTables, config: &ScanConfig) -> RowResult {
    let max_i = n / 2;
    if max_i == 0 {
        return RowResult {
            n,
            weak_counterexample: None,
            near_misses: Vec::new(),
            near_miss_count: 0,
            min_shared_prime: None,
            max_shared_prime: None,
            stage_timings: None,
            diagnostics: config.collect_row_metrics.then(|| RowDiagnostics {
                gap: 0,
                i_limit: 0,
                primes_in_play: 0,
                bitmap_supports: 0,
                interval_supports: 0,
                or_words_touched: 0,
            }),
        };
    }
    assert!(
        n <= tables.limit(),
        "PrimeTables limit {} is below n={n}",
        tables.limit()
    );

    let prev = tables.prev_prime(n);
    let gap = if prev == 0 { n } else { n - prev };
    let i_limit = max_i.min(gap);
    if i_limit == 0 {
        return RowResult {
            n,
            weak_counterexample: None,
            near_misses: Vec::new(),
            near_miss_count: 0,
            min_shared_prime: None,
            max_shared_prime: None,
            stage_timings: config.profile_stages.then_some(StageTimings {
                support_build_micros: 0,
                weak_scan_micros: 0,
                near_miss_micros: 0,
            }),
            diagnostics: config.collect_row_metrics.then(|| RowDiagnostics {
                gap,
                i_limit,
                primes_in_play: 0,
                bitmap_supports: 0,
                interval_supports: 0,
                or_words_touched: 0,
            }),
        };
    }

    let mut primes_seen: HashSet<u32> = HashSet::new();
    let mut primes_in_play: Vec<u32> = Vec::new();
    let mut supports: Vec<Support> = Vec::new();

    let mut near_misses: Vec<PairRecord> = Vec::new();
    let mut near_miss_count: usize = 0;
    let mut min_shared_prime: Option<u32> = None;
    let mut max_shared_prime: Option<u32> = None;

    let mut weak_union: Vec<(u32, u32)> = Vec::new();
    let mut weak_merge_buf: Vec<(u32, u32)> = Vec::new();
    let mut strong_coverage = config
        .near_miss_mode
        .collect_counts()
        .then(|| vec![0u64; bitset_len(max_i)]);

    let mut support_build_micros: u64 = 0;
    let mut weak_scan_micros: u64 = 0;
    let mut near_miss_micros: u64 = 0;
    let mut or_words_touched: u64 = 0;
    let collect_row_metrics = config.collect_row_metrics;

    for i in 1..=i_limit {
        // Incrementally factor the tail (n - i + 1).
        let term = n - i + 1;
        absorb_tail_factors(
            term,
            n,
            max_i,
            tables.spf(),
            config,
            &mut primes_seen,
            &mut primes_in_play,
            &mut supports,
            &mut support_build_micros,
        );

        let weak_t0 = config.profile_stages.then_some(Instant::now());
        weak_union.clear();
        weak_merge_buf.clear();
        if let Some(bits) = strong_coverage.as_mut() {
            bits.fill(0);
        }

        for (idx, &p) in primes_in_play.iter().enumerate() {
            if p < i {
                continue;
            }
            let support = &supports[idx];
            if support.contains(i) {
                let intervals = support.intervals();
                merge_sorted_union(&weak_union, intervals, &mut weak_merge_buf);
                std::mem::swap(&mut weak_union, &mut weak_merge_buf);
                weak_merge_buf.clear();
                if let Some(strong_bits) = strong_coverage.as_mut() {
                    if p > i {
                        if collect_row_metrics {
                            support.or_into_with_stats(strong_bits, &mut or_words_touched);
                        } else {
                            support.or_into(strong_bits);
                        }
                    }
                }
            }
        }
        if let Some(t0) = weak_t0 {
            weak_scan_micros += t0.elapsed().as_micros() as u64;
        }

        let search_start = i + 1;
        if let Some(j) = first_gap_in_coverage(&weak_union, search_start, max_i) {
            let pair =
                build_pair_record(n, i, j, &supports, &primes_in_play, config.collect_shared);
            return RowResult {
                n,
                weak_counterexample: Some(pair),
                near_misses,
                near_miss_count,
                min_shared_prime,
                max_shared_prime,
                stage_timings: config.profile_stages.then_some(StageTimings {
                    support_build_micros,
                    weak_scan_micros,
                    near_miss_micros,
                }),
                diagnostics: collect_row_metrics.then(|| {
                    build_row_diagnostics(
                        gap,
                        i_limit,
                        &primes_in_play,
                        &supports,
                        or_words_touched,
                    )
                }),
            };
        }

        if config.near_miss_mode.collect_counts() {
            let near_t0 = config.profile_stages.then_some(Instant::now());
            if let Some(strong_bits) = strong_coverage.as_ref() {
                let missing_count = count_unset(strong_bits, search_start, max_i);
                if missing_count > 0 {
                    near_miss_count += missing_count;
                    if config.near_miss_mode.collect_samples() {
                        let limit = (max_i - i) as usize;
                        let sample_js = sample_unset(strong_bits, search_start, max_i, limit);
                        for j in sample_js {
                            let pair = build_pair_record(
                                n,
                                i,
                                j,
                                &supports,
                                &primes_in_play,
                                config.collect_shared,
                            );
                            if let Some(&min_p) = pair.shared_primes_geq_i.iter().min() {
                                min_shared_prime =
                                    Some(min_shared_prime.map_or(min_p, |prev| prev.min(min_p)));
                            }
                            if let Some(&max_p) = pair.shared_primes_geq_i.iter().max() {
                                max_shared_prime =
                                    Some(max_shared_prime.map_or(max_p, |prev| prev.max(max_p)));
                            }
                            near_misses.push(pair);
                        }
                    }
                }
            }
            if let Some(t0) = near_t0 {
                near_miss_micros += t0.elapsed().as_micros() as u64;
            }
        }
    }

    RowResult {
        n,
        weak_counterexample: None,
        near_misses,
        near_miss_count,
        min_shared_prime,
        max_shared_prime,
        stage_timings: config.profile_stages.then_some(StageTimings {
            support_build_micros,
            weak_scan_micros,
            near_miss_micros,
        }),
        diagnostics: collect_row_metrics.then(|| {
            build_row_diagnostics(gap, i_limit, &primes_in_play, &supports, or_words_touched)
        }),
    }
}

/// Scan a range and return the first weak counterexample, if any.
pub fn scan_range(
    n_min: u32,
    n_max: u32,
    tables: &PrimeTables,
    config: &ScanConfig,
) -> Option<PairRecord> {
    for n in n_min..=n_max {
        let row = scan_row(n, tables, config);
        if let Some(pair) = row.weak_counterexample {
            return Some(pair);
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn primes_match_known_small_values() {
        let primes = primes_up_to(30);
        assert_eq!(primes, vec![2, 3, 5, 7, 11, 13, 17, 19, 23, 29]);
    }

    #[test]
    fn no_weak_counterexamples_small_rows() {
        let cfg = ScanConfig {
            near_miss_mode: NearMissMode::None,
            collect_shared: false,
            ..Default::default()
        };
        let tables = PrimeTables::up_to(40);
        for n in 4..15 {
            let row = scan_row(n, &tables, &cfg);
            assert!(
                row.weak_counterexample.is_none(),
                "unexpected counterexample at n={n}"
            );
        }
    }

    #[test]
    fn canonical_near_misses_for_n28() {
        let cfg = ScanConfig {
            near_miss_mode: NearMissMode::All,
            collect_shared: true,
            ..Default::default()
        };
        let tables = PrimeTables::up_to(30);
        let row = scan_row(28, &tables, &cfg);
        assert!(row.weak_counterexample.is_none());
        let mut pairs: Vec<(u32, u32, Vec<u32>)> = row
            .near_misses
            .iter()
            .map(|p| (p.i, p.j, p.shared_primes_geq_i.clone()))
            .collect();
        pairs.sort();
        assert!(pairs.contains(&(3, 14, vec![3])));
        assert!(pairs.contains(&(5, 14, vec![5])));
    }

    #[test]
    fn strong_fails_but_weak_holds_counts() {
        let cfg = ScanConfig {
            near_miss_mode: NearMissMode::Count,
            collect_shared: false,
            ..Default::default()
        };
        let tables = PrimeTables::up_to(30);
        let row = scan_row(28, &tables, &cfg);
        assert_eq!(row.weak_counterexample, None);
        assert!(row.near_miss_count > 0);
    }

    #[test]
    fn two_digit_intervals_match_lucas_divisibility() {
        for n in 5..60 {
            let max_i = n / 2;
            let primes = primes_up_to(n);
            for &p in primes.iter().filter(|&&p| p > n / 3) {
                let support = Support::Intervals(two_digit_intervals(n, p, max_i));
                for k in 1..=max_i {
                    let expected = lucas_divides(n, k, p);
                    assert_eq!(
                        support.contains(k),
                        expected,
                        "n={n}, p={p}, k={k} expected divisibility {expected}"
                    );
                }
            }
        }
    }

    #[test]
    fn lucas_bitmap_support_matches_divisibility() {
        for n in 5..60 {
            let max_i = n / 2;
            let primes = primes_up_to(n);
            for &p in primes.iter().filter(|&&p| p <= n / 3) {
                let support = bitmap_support(build_lucas_bitmap_support(n, p, max_i), max_i);
                for k in 1..=max_i {
                    let expected = lucas_divides(n, k, p);
                    assert_eq!(
                        support.contains(k),
                        expected,
                        "bitmap mismatch for n={n}, p={p}, k={k}"
                    );
                }
            }
        }
    }

    #[test]
    fn lucas_interval_support_matches_divisibility() {
        for n in 20..80 {
            let max_i = n / 2;
            let primes = primes_up_to(n);
            for &p in primes.iter().filter(|&&p| p <= n / 3 && p > 3 && p < max_i) {
                let support = support_for_prime_with_strategy(n, p, max_i, 3, Strategy::Lucas);
                for k in 1..=max_i {
                    let expected = lucas_divides(n, k, p);
                    assert_eq!(
                        support.contains(k),
                        expected,
                        "interval mismatch for n={n}, p={p}, k={k}"
                    );
                }
            }
        }
    }

    #[test]
    fn largest_prime_gap_covers_suffix() {
        let tables = PrimeTables::up_to(200);
        for n in 5..200 {
            let p = tables.prev_prime(n);
            if p == 0 {
                continue;
            }
            let gap = n - p;
            let max_i = n / 2;
            for i in (gap + 1)..=max_i {
                assert!(
                    lucas_divides(n, i, p),
                    "largest prime p={p} should divide C({n},{i}) for i>gap={gap}"
                );
            }
        }
    }

    #[test]
    fn legendre_matches_lucas_small_range() {
        let tables = PrimeTables::up_to(40);
        let mut cfg = ScanConfig::default();
        cfg.collect_shared = true;
        cfg.near_miss_mode = NearMissMode::All;
        for n in 4..20 {
            cfg.strategy = Strategy::Lucas;
            let lucas_row = scan_row(n, &tables, &cfg);
            cfg.strategy = Strategy::Legendre;
            let legendre_row = scan_row(n, &tables, &cfg);
            assert_eq!(
                lucas_row.weak_counterexample.is_some(),
                legendre_row.weak_counterexample.is_some(),
                "mismatch at n={n}"
            );
            let mut l_pairs: Vec<(u32, u32, Vec<u32>)> = lucas_row
                .near_misses
                .iter()
                .map(|p| (p.i, p.j, p.shared_primes_geq_i.clone()))
                .collect();
            let mut le_pairs: Vec<(u32, u32, Vec<u32>)> = legendre_row
                .near_misses
                .iter()
                .map(|p| (p.i, p.j, p.shared_primes_geq_i.clone()))
                .collect();
            l_pairs.sort();
            le_pairs.sort();
            assert_eq!(l_pairs, le_pairs);
        }
    }
}
