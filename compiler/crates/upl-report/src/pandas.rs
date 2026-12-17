//! The few pandas and NumPy computations the report shows, reproduced exactly: the number
//! format of `DataFrame.to_json` (ujson, 10 decimals), `pd.cut(values, bins=12,
//! include_lowest=True)` with its interval labels, the median, and Python's `'{:g}'`.

use upl_exec::uprobe::python_float;

/// The number `DataFrame.to_json` writes for `v` (pandas' ujson with `double_precision=10`),
/// as Python reads it back: fixed notation rounded to 10 decimals between 1e-15 and 1e16,
/// else `%.10g`.
pub fn to_json_number(v: f64) -> f64 {
    let text = to_json_text(v);
    text.parse().unwrap_or(v)
}

fn to_json_text(value: f64) -> String {
    if value == 0.0 {
        return "0.0".into();
    }
    let negative = value < 0.0;
    let v = value.abs();
    let sign = if negative { "-" } else { "" };
    const PRECISION: u32 = 10;
    let thres_max = 1e16 - 1.0;
    let thres_min = 1e-15;
    if v > thres_max || v < thres_min {
        return format!("{sign}{}", c_g(v, PRECISION as usize));
    }
    let pow10 = 10u64.pow(PRECISION) as f64;
    let mut whole = v as u64;
    let tmp = (v - whole as f64) * pow10;
    let mut frac = tmp as u64;
    let diff = tmp - frac as f64;
    if diff > 0.5 {
        frac += 1;
        if frac as f64 >= pow10 {
            frac = 0;
            whole += 1;
        }
    } else if diff == 0.5 && (frac == 0 || frac & 1 == 1) {
        frac += 1;
    }
    if frac == 0 {
        return format!("{sign}{whole}.0");
    }
    let digits = format!("{frac:0width$}", width = PRECISION as usize);
    format!("{sign}{whole}.{}", digits.trim_end_matches('0'))
}

/// C's `%.<precision>g` (also Python's `'{:.<precision>g}'`): `precision` significant digits,
/// trailing zeros removed, exponent form when the exponent is below -4 or not below
/// `precision`.
pub fn c_g(v: f64, precision: usize) -> String {
    if v == 0.0 {
        return if v.is_sign_negative() { "-0" } else { "0" }.into();
    }
    if !v.is_finite() {
        return if v.is_nan() {
            "nan".into()
        } else if v > 0.0 {
            "inf".into()
        } else {
            "-inf".into()
        };
    }
    let p = precision.max(1);
    let sci = format!("{:.*e}", p - 1, v);
    let (mantissa, exponent) = sci.split_once('e').expect("exponent");
    let exponent: i32 = exponent.parse().expect("exponent digits");
    let strip = |s: String| -> String {
        if s.contains('.') {
            s.trim_end_matches('0').trim_end_matches('.').to_string()
        } else {
            s
        }
    };
    if exponent < -4 || exponent >= p as i32 {
        let sign = if exponent < 0 { '-' } else { '+' };
        format!(
            "{}e{sign}{:02}",
            strip(mantissa.to_string()),
            exponent.abs()
        )
    } else {
        let decimals = (p as i32 - 1 - exponent).max(0) as usize;
        strip(format!("{v:.decimals$}"))
    }
}

/// Python `'{:g}'.format(v)`.
pub fn g(v: f64) -> String {
    c_g(v, 6)
}

/// NumPy's median of finite values (the mean of the two middle ones for an even count).
pub fn median(values: &[f64]) -> f64 {
    let mut sorted = values.to_vec();
    sorted.sort_by(f64::total_cmp);
    let n = sorted.len();
    if n % 2 == 1 {
        sorted[n / 2]
    } else {
        (0.0 + sorted[n / 2 - 1] + sorted[n / 2]) / 2.0
    }
}

/// `np.linspace(start, stop, num)` with its endpoint.
fn linspace(start: f64, stop: f64, num: usize) -> Vec<f64> {
    let div = (num - 1) as f64;
    let delta = stop - start;
    let step = delta / div;
    let mut y: Vec<f64> = (0..num)
        .map(|i| {
            if step == 0.0 {
                i as f64 / div * delta + start
            } else {
                i as f64 * step + start
            }
        })
        .collect();
    y[num - 1] = stop;
    y
}

/// NumPy's `power_of_ten`.
fn power_of_ten(n: i32) -> f64 {
    const P10: [f64; 9] = [1e0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8];
    if n < 9 {
        P10[n as usize]
    } else {
        let mut ret = 1e9;
        let mut k = n;
        while k > 9 {
            ret *= 10.0;
            k -= 1;
        }
        ret
    }
}

/// `np.around(x, decimals)` for `decimals >= 0`.
fn around(x: f64, decimals: i32) -> f64 {
    let f = power_of_ten(decimals);
    (x * f).round_ties_even() / f
}

/// pandas `_round_frac`: rounds the fractional part to `precision` significant digits.
fn round_frac(x: f64, precision: i32) -> f64 {
    if !x.is_finite() || x == 0.0 {
        return x;
    }
    let whole = x.trunc();
    let frac = x - whole;
    let digits = if whole == 0.0 {
        -(frac.abs().log10().floor() as i32) - 1 + precision
    } else {
        precision
    };
    around(x, digits)
}

/// pandas `_infer_precision`.
fn infer_precision(base: i32, bins: &[f64]) -> i32 {
    for precision in base..20 {
        let mut levels: Vec<f64> = bins.iter().map(|b| round_frac(*b, precision)).collect();
        levels.sort_by(f64::total_cmp);
        levels.dedup();
        if levels.len() == bins.len() {
            return precision;
        }
    }
    base
}

/// `pd.cut(values, bins=n, include_lowest=True).value_counts(sort=False)`: the label and
/// count of each of the `n` intervals.
pub fn cut(values: &[f64], n: usize) -> Vec<(String, usize)> {
    let mut mn = values.iter().copied().fold(f64::INFINITY, f64::min);
    let mut mx = values.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let bins = if mn == mx {
        mn -= if mn != 0.0 { 0.001 * mn.abs() } else { 0.001 };
        mx += if mx != 0.0 { 0.001 * mx.abs() } else { 0.001 };
        linspace(mn, mx, n + 1)
    } else {
        let mut bins = linspace(mn, mx, n + 1);
        let adj = (mx - mn) * 0.001;
        bins[0] -= adj;
        bins
    };
    let mut counts = vec![0usize; n];
    for x in values {
        // `bins.searchsorted(x, side="left")`; the lowest edge belongs to the first bin.
        let id = if *x == bins[0] {
            1
        } else {
            bins.partition_point(|b| b < x)
        };
        if (1..=n).contains(&id) {
            counts[id - 1] += 1;
        }
    }
    let precision = infer_precision(3, &bins);
    let mut breaks: Vec<f64> = bins.iter().map(|b| round_frac(*b, precision)).collect();
    breaks[0] -= 1.0 / power_of_ten(precision);
    (0..n)
        .map(|i| {
            (
                format!(
                    "({}, {}]",
                    python_float(breaks[i]),
                    python_float(breaks[i + 1])
                ),
                counts[i],
            )
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn to_json_numbers_are_those_of_pandas() {
        // From `pd.DataFrame({"x": vals}).to_json(orient="records")` (pandas 3.0.6).
        let cases: &[(f64, &str)] = &[
            (0.4666666666666667, "0.4666666667"),
            (64.09413057384315, "64.0941305738"),
            (0.00031159118026152614, "0.0003115912"),
            (1e-11, "0.0"),
            (1.23456789012345e-7, "0.0000001235"),
            (123456789.12345679, "123456789.123456791"),
            (1e15, "1000000000000000.0"),
            (1.5e16, "1.5e+16"),
            (-0.0, "0.0"),
            (63.0, "63.0"),
            (1e-5, "0.00001"),
            (0.99999999996, "1.0"),
            (-34.73110068642939, "-34.7311006864"),
            (1.7976931348623157e308, "1.797693135e+308"),
            (5e-324, "4.940656458e-324"),
            (99.99999999996, "100.0"),
        ];
        for (v, want) in cases {
            assert_eq!(to_json_text(*v), *want, "{v}");
        }
    }

    #[test]
    fn g_is_python_g() {
        assert_eq!(g(50.0), "50");
        assert_eq!(g(0.6), "0.6");
        assert_eq!(g(390.0), "390");
        assert_eq!(g(1e-7), "1e-07");
        assert_eq!(g(1234567.0), "1.23457e+06");
        assert_eq!(g(37.5), "37.5");
    }

    #[test]
    fn cut_labels_are_those_of_pandas() {
        let values = [0.4, 0.6, 0.5, 0.45, 0.55];
        let bins = cut(&values, 12);
        assert_eq!(bins[0].0, "(0.399, 0.417]");
        assert_eq!(bins[11].0, "(0.583, 0.6]");
        assert_eq!(bins.iter().map(|b| b.1).sum::<usize>(), 5);
    }
}
