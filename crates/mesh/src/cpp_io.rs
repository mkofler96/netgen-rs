//! Just enough of C++ iostreams to read and write netgen's text formats
//! byte for byte like upstream.
//!
//! [`Ostream`] keeps the formatting state that matters (`precision`,
//! `fixed`, `showpoint`, one-shot `width`) and formats numbers like libc++,
//! which delegates to `printf("%.*g")` / `printf("%.*f")`. Rust's float
//! formatting is exact and rounds ties to even, like the C libraries, so the
//! digits agree.
//!
//! [`Istream`] reads whitespace-separated tokens and numbers like `>>`, and
//! lines like `std::getline`. Unlike a C++ stream it does not silently stop
//! on malformed input: reading a number that is not there is an error.

use std::fmt::{self, Write as _};

/// An output stream with C++ formatting state.
#[derive(Debug)]
pub struct Ostream {
    buf: String,
    precision: usize,
    fixed: bool,
    showpoint: bool,
    width: usize,
}

impl Default for Ostream {
    fn default() -> Self {
        Self { buf: String::new(), precision: 6, fixed: false, showpoint: false, width: 0 }
    }
}

impl Ostream {
    /// The text written so far.
    pub fn into_string(self) -> String {
        self.buf
    }

    /// `ost.precision(p)`
    pub fn precision(&mut self, p: usize) {
        self.precision = p;
    }

    /// `ost.setf(ios::fixed, ios::floatfield)`
    pub fn fixed(&mut self) {
        self.fixed = true;
    }

    /// `ost.setf(ios::showpoint)`
    pub fn showpoint(&mut self) {
        self.showpoint = true;
    }

    /// `ost.width(w)`: applies to the next output only.
    pub fn width(&mut self, w: usize) -> &mut Self {
        self.width = w;
        self
    }

    fn put_padded(&mut self, s: &str) {
        let w = std::mem::take(&mut self.width);
        for _ in s.chars().count()..w {
            self.buf.push(' ');
        }
        self.buf.push_str(s);
    }

    /// `ost << s`
    pub fn s(&mut self, s: &str) -> &mut Self {
        self.put_padded(s);
        self
    }

    /// `ost << i` for any integer.
    pub fn i(&mut self, i: impl Into<i64>) -> &mut Self {
        let s = i.into().to_string();
        self.put_padded(&s);
        self
    }

    /// `ost << x` for a double.
    pub fn f(&mut self, x: f64) -> &mut Self {
        let s = if self.fixed {
            format_fixed(x, self.precision, self.showpoint)
        } else {
            format_general(x, self.precision, self.showpoint)
        };
        self.put_padded(&s);
        self
    }

    /// `ost << endl`
    pub fn endl(&mut self) -> &mut Self {
        self.buf.push('\n');
        self
    }
}

fn non_finite(x: f64) -> Option<&'static str> {
    if x.is_nan() {
        Some(if x.is_sign_negative() { "-nan" } else { "nan" })
    } else if x.is_infinite() {
        Some(if x < 0.0 { "-inf" } else { "inf" })
    } else {
        None
    }
}

/// `printf("%.*f")`, with `#` if `showpoint`.
pub fn format_fixed(x: f64, precision: usize, showpoint: bool) -> String {
    if let Some(s) = non_finite(x) {
        return s.to_owned();
    }
    let mut s = format!("{x:.precision$}");
    if showpoint && precision == 0 {
        s.push('.');
    }
    s
}

/// `printf("%.*g")`, with `#` if `showpoint`.
pub fn format_general(x: f64, precision: usize, showpoint: bool) -> String {
    if let Some(s) = non_finite(x) {
        return s.to_owned();
    }
    let p = precision.max(1);
    // the exponent after rounding to p significant digits decides the style
    let e = format!("{:.*e}", p - 1, x);
    let (mantissa, exp) = e.split_once('e').unwrap_or_else(|| unreachable!());
    let exp: i32 = exp.parse().unwrap_or_else(|_| unreachable!());

    let strip = |s: &mut String| {
        if s.contains('.') {
            while s.ends_with('0') {
                s.pop();
            }
            if s.ends_with('.') {
                s.pop();
            }
        }
    };

    if (p as i32) > exp && exp >= -4 {
        let decimals = (p as i32 - 1 - exp) as usize;
        let mut s = format!("{x:.decimals$}");
        if showpoint {
            if !s.contains('.') {
                s.push('.');
            }
        } else {
            strip(&mut s);
        }
        s
    } else {
        let mut m = mantissa.to_owned();
        if showpoint {
            if !m.contains('.') {
                m.push('.');
            }
        } else {
            strip(&mut m);
        }
        let sign = if exp < 0 { '-' } else { '+' };
        let _ = write!(m, "e{sign}{:02}", exp.unsigned_abs());
        m
    }
}

/// A malformed input file.
#[derive(Clone, PartialEq, Eq, Debug)]
pub struct ParseError {
    /// 1-based line of the problem.
    pub line: usize,
    /// What went wrong.
    pub msg: String,
}

impl fmt::Display for ParseError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "line {}: {}", self.line, self.msg)
    }
}

impl std::error::Error for ParseError {}

/// An input stream over a text, reading like C++ `>>` and `getline`.
#[derive(Debug)]
pub struct Istream<'a> {
    s: &'a [u8],
    pos: usize,
}

/// `isspace` in the C locale.
fn is_space(c: u8) -> bool {
    matches!(c, b' ' | b'\t' | b'\n' | b'\x0b' | b'\x0c' | b'\r')
}

impl<'a> Istream<'a> {
    /// A stream reading `s` from the start.
    pub fn new(s: &'a str) -> Self {
        Self { s: s.as_bytes(), pos: 0 }
    }

    /// An error at the current position.
    pub fn error(&self, msg: impl Into<String>) -> ParseError {
        let end = self.pos.min(self.s.len());
        let line = 1 + self.s[..end].iter().filter(|&&c| c == b'\n').count();
        ParseError { line, msg: msg.into() }
    }

    fn skip_ws(&mut self) {
        while self.pos < self.s.len() && is_space(self.s[self.pos]) {
            self.pos += 1;
        }
    }

    fn peek(&self) -> Option<u8> {
        self.s.get(self.pos).copied()
    }

    fn slice(&self, start: usize) -> &'a str {
        // tokens split at ASCII bytes, so they are valid UTF-8
        std::str::from_utf8(&self.s[start..self.pos]).unwrap_or_else(|_| unreachable!())
    }

    /// `ist >> string`: the next whitespace-delimited token, `None` at the
    /// end.
    pub fn word(&mut self) -> Option<&'a str> {
        self.skip_ws();
        let start = self.pos;
        while self.pos < self.s.len() && !is_space(self.s[self.pos]) {
            self.pos += 1;
        }
        (self.pos > start).then(|| self.slice(start))
    }

    /// `ist >> int`, but `None` instead of setting `failbit`.
    ///
    /// Like libc++, a sign is consumed even if no digits follow.
    pub fn try_int(&mut self) -> Option<i32> {
        self.skip_ws();
        let start = self.pos;
        if matches!(self.peek(), Some(b'+' | b'-')) {
            self.pos += 1;
        }
        let digits = self.pos;
        while matches!(self.peek(), Some(b'0'..=b'9')) {
            self.pos += 1;
        }
        if self.pos == digits {
            return None;
        }
        self.slice(start).parse().ok()
    }

    /// `ist >> int`
    pub fn int(&mut self) -> Result<i32, ParseError> {
        self.try_int().ok_or_else(|| self.error("expected an integer"))
    }

    /// Advances over a number token (sign, digits, fraction, exponent) and
    /// returns where it started.
    fn number_token(&mut self) -> usize {
        self.skip_ws();
        let start = self.pos;
        if matches!(self.peek(), Some(b'+' | b'-')) {
            self.pos += 1;
        }
        let mut ndigits = 0;
        while matches!(self.peek(), Some(b'0'..=b'9')) {
            self.pos += 1;
            ndigits += 1;
        }
        if self.peek() == Some(b'.') {
            self.pos += 1;
            while matches!(self.peek(), Some(b'0'..=b'9')) {
                self.pos += 1;
                ndigits += 1;
            }
        }
        if ndigits > 0 && matches!(self.peek(), Some(b'e' | b'E')) {
            self.pos += 1;
            if matches!(self.peek(), Some(b'+' | b'-')) {
                self.pos += 1;
            }
            while matches!(self.peek(), Some(b'0'..=b'9')) {
                self.pos += 1;
            }
        }
        start
    }

    /// `ist >> double`
    pub fn double(&mut self) -> Result<f64, ParseError> {
        let start = self.number_token();
        let tok = self.slice(start);
        tok.parse().map_err(|_| self.error(format!("expected a number, found {tok:?}")))
    }

    /// `ist >> ch`: the next non-whitespace byte, `None` at the end.
    pub fn char(&mut self) -> Option<u8> {
        self.skip_ws();
        let c = self.peek()?;
        self.pos += 1;
        Some(c)
    }

    /// `ist.get(ch)`: the next byte, whitespace included.
    pub fn get_char(&mut self) -> Option<u8> {
        let c = self.peek()?;
        self.pos += 1;
        Some(c)
    }

    /// `ist.putback(ch)`: steps back one byte.
    pub fn putback(&mut self) {
        self.pos -= 1;
    }

    /// `ist.get(buf, n, delim)`: everything up to (not including) `delim` or
    /// the end.
    pub fn get_until(&mut self, delim: u8) -> &'a str {
        let start = self.pos;
        while self.pos < self.s.len() && self.s[self.pos] != delim {
            self.pos += 1;
        }
        self.slice(start)
    }

    /// `ist >> float`: parsed directly in single precision, like `strtof`.
    pub fn float(&mut self) -> Result<f32, ParseError> {
        let start = self.number_token();
        let tok = self.slice(start);
        tok.parse().map_err(|_| self.error(format!("expected a number, found {tok:?}")))
    }

    /// Skips one `' '` or `'\t'` if it comes next.
    pub fn skip_one_blank(&mut self) {
        if matches!(self.peek(), Some(b' ' | b'\t')) {
            self.pos += 1;
        }
    }

    /// Everything not read yet.
    pub fn rest(&mut self) -> &'a str {
        let start = self.pos;
        self.pos = self.s.len();
        self.slice(start)
    }

    /// `std::getline(ist, line)`: the rest of the current line without the
    /// newline; `None` (failure) only at the very end.
    pub fn line(&mut self) -> Option<&'a str> {
        if self.pos >= self.s.len() {
            return None;
        }
        let start = self.pos;
        while self.pos < self.s.len() && self.s[self.pos] != b'\n' {
            self.pos += 1;
        }
        let line = self.slice(start);
        if self.pos < self.s.len() {
            self.pos += 1;
        }
        Some(line)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn general_format_matches_printf() {
        let g = |x, p| format_general(x, p, false);
        assert_eq!(g(0.1, 6), "0.1");
        assert_eq!(g(1e-5, 6), "1e-05");
        assert_eq!(g(123456789.0, 6), "1.23457e+08");
        assert_eq!(g(100000.0, 6), "100000");
        assert_eq!(g(1e6, 6), "1e+06");
        assert_eq!(g(1.234375, 6), "1.23438");
        assert_eq!(g(9.9999996, 6), "10");
        assert_eq!(g(0.0, 6), "0");
        assert_eq!(g(-0.0, 6), "-0");
        assert_eq!(g(0.30000000000000004, 16), "0.3");
        assert_eq!(g(1e100, 16), "1e+100");
        assert_eq!(g(0.5, 0), "0.5");
        assert_eq!(format_general(2.0, 6, true), "2.00000");
        assert_eq!(format_general(1e10, 1, true), "1.e+10");
    }

    #[test]
    fn fixed_format_matches_printf() {
        assert_eq!(format_fixed(1.5, 16, true), "1.5000000000000000");
        assert_eq!(format_fixed(-0.0, 8, true), "-0.00000000");
        assert_eq!(format_fixed(0.125, 2, false), "0.12");
        assert_eq!(format_fixed(2.5, 0, true), "2.");
    }

    #[test]
    fn widths_pad_left() {
        let mut o = Ostream::default();
        o.width(8).i(42).s(" ").width(6).s("ab").f(0.5);
        assert_eq!(o.into_string(), "      42     ab0.5");
    }

    #[test]
    fn istream_reads_like_cpp() {
        let mut is = Istream::new("  12 -3.5e2 word\n1 rest of line\n\nx");
        assert_eq!(is.int(), Ok(12));
        assert_eq!(is.double(), Ok(-350.0));
        assert_eq!(is.try_int(), None);
        assert_eq!(is.word(), Some("word"));
        assert_eq!(is.line(), Some(""));
        assert_eq!(is.int(), Ok(1));
        assert_eq!(is.line(), Some(" rest of line"));
        assert_eq!(is.line(), Some(""));
        assert_eq!(is.line(), Some("x"));
        assert_eq!(is.line(), None);
        assert_eq!(is.word(), None);
    }
}
