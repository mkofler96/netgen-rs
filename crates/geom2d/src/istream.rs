//! The parts of C++'s `std::istream` the geometry loaders rely on, with its
//! state flags: formatted reads skip whitespace, a failed read sets the fail
//! bit and every later read fails, reading at the end sets the eof bit.
//! The loaders' control flow depends on these details.

/// An input stream over a byte buffer.
pub(crate) struct IStream {
    buf: Vec<u8>,
    pos: usize,
    eof: bool,
    fail: bool,
}

/// `isspace` in the C locale.
pub(crate) fn is_space(c: u8) -> bool {
    matches!(c, b' ' | b'\t' | b'\n' | b'\x0b' | b'\x0c' | b'\r')
}

impl IStream {
    pub(crate) fn new(text: &str) -> Self {
        Self { buf: text.as_bytes().to_vec(), pos: 0, eof: false, fail: false }
    }

    /// `good()`
    pub(crate) fn good(&self) -> bool {
        !self.eof && !self.fail
    }

    /// `eof()`
    pub(crate) fn eof(&self) -> bool {
        self.eof
    }

    /// `get(ch)`: `None` (and `ch` unchanged upstream) on failure.
    pub(crate) fn get(&mut self) -> Option<u8> {
        if !self.good() {
            self.fail = true;
            return None;
        }
        if self.pos >= self.buf.len() {
            self.eof = true;
            self.fail = true;
            return None;
        }
        self.pos += 1;
        Some(self.buf[self.pos - 1])
    }

    /// `putback(ch)`: clears the eof bit, then fails on a failed stream.
    pub(crate) fn putback(&mut self) {
        self.eof = false;
        if self.fail || self.pos == 0 {
            self.fail = true;
            return;
        }
        self.pos -= 1;
    }

    /// The sentry of formatted input: fails on a bad stream, skips
    /// whitespace (eof and fail at the end).
    fn sentry(&mut self) -> bool {
        if !self.good() {
            self.fail = true;
            return false;
        }
        while self.pos < self.buf.len() && is_space(self.buf[self.pos]) {
            self.pos += 1;
        }
        if self.pos >= self.buf.len() {
            self.eof = true;
            self.fail = true;
            return false;
        }
        true
    }

    fn peek_is(&self, f: impl Fn(u8) -> bool) -> bool {
        self.pos < self.buf.len() && f(self.buf[self.pos])
    }

    fn at_end(&mut self) {
        if self.pos >= self.buf.len() {
            self.eof = true;
        }
    }

    /// `>> ch`
    pub(crate) fn read_char(&mut self) -> Option<u8> {
        if !self.sentry() {
            return None;
        }
        self.pos += 1;
        Some(self.buf[self.pos - 1])
    }

    /// `>> string` (a whitespace-delimited word).
    pub(crate) fn read_word(&mut self) -> Option<String> {
        if !self.sentry() {
            return None;
        }
        let start = self.pos;
        while self.peek_is(|c| !is_space(c)) {
            self.pos += 1;
        }
        self.at_end();
        Some(String::from_utf8_lossy(&self.buf[start..self.pos]).into_owned())
    }

    /// The longest prefix of a decimal number at the read position.
    fn scan_number(&mut self, float: bool) -> Option<String> {
        if !self.sentry() {
            return None;
        }
        let start = self.pos;
        if self.peek_is(|c| c == b'+' || c == b'-') {
            self.pos += 1;
        }
        let mut digits = 0;
        while self.peek_is(|c| c.is_ascii_digit()) {
            self.pos += 1;
            digits += 1;
        }
        if float {
            if self.peek_is(|c| c == b'.') {
                self.pos += 1;
                while self.peek_is(|c| c.is_ascii_digit()) {
                    self.pos += 1;
                    digits += 1;
                }
            }
            if digits > 0 && self.peek_is(|c| c == b'e' || c == b'E') {
                self.pos += 1;
                if self.peek_is(|c| c == b'+' || c == b'-') {
                    self.pos += 1;
                }
                while self.peek_is(|c| c.is_ascii_digit()) {
                    self.pos += 1;
                }
            }
        }
        self.at_end();
        if digits == 0 {
            self.fail = true;
            return None;
        }
        Some(String::from_utf8_lossy(&self.buf[start..self.pos]).into_owned())
    }

    /// `>> int`; 0 on failure (C++11).
    pub(crate) fn read_int(&mut self) -> i32 {
        match self.scan_number(false) {
            Some(s) => s.parse().unwrap_or_else(|_| {
                self.fail = true;
                0
            }),
            None => 0,
        }
    }

    /// `>> double`; 0 on failure (C++11).
    pub(crate) fn read_f64(&mut self) -> f64 {
        match self.scan_number(true) {
            Some(s) => s.parse().unwrap_or_else(|_| {
                self.fail = true;
                0.0
            }),
            None => 0.0,
        }
    }
}

/// `strtod`: the value of the longest decimal number prefix of `s` and its
/// length (0 if there is none).
pub(crate) fn strtod(s: &str) -> (f64, usize) {
    let b = s.as_bytes();
    let mut i = 0;
    while i < b.len() && is_space(b[i]) {
        i += 1;
    }
    let start = i;
    if i < b.len() && (b[i] == b'+' || b[i] == b'-') {
        i += 1;
    }
    let lower = s[i..].to_ascii_lowercase();
    if lower.starts_with("inf") || lower.starts_with("nan") {
        // not finite: Flags treats the value as a string
        return (f64::NAN, 0);
    }
    let mut digits = 0;
    while i < b.len() && b[i].is_ascii_digit() {
        i += 1;
        digits += 1;
    }
    if i < b.len() && b[i] == b'.' {
        i += 1;
        while i < b.len() && b[i].is_ascii_digit() {
            i += 1;
            digits += 1;
        }
    }
    if digits == 0 {
        return (0.0, 0);
    }
    if i < b.len() && (b[i] == b'e' || b[i] == b'E') {
        let mut j = i + 1;
        if j < b.len() && (b[j] == b'+' || b[j] == b'-') {
            j += 1;
        }
        if j < b.len() && b[j].is_ascii_digit() {
            while j < b.len() && b[j].is_ascii_digit() {
                j += 1;
            }
            i = j;
        }
    }
    (s[start..i].parse().unwrap_or(0.0), i)
}

/// The flags of a command line (`ngcore::Flags`, the parts the loaders
/// use).
#[derive(Default, Debug)]
pub(crate) struct Flags {
    strflags: Vec<(String, String)>,
    numflags: Vec<(String, f64)>,
    defflags: Vec<String>,
}

impl Flags {
    /// `SetCommandLineFlag`: `-name` defines a flag, `-name=value` sets a
    /// number or, if `value` is no number, a string; list flags (`[`) are
    /// ignored.
    pub(crate) fn set_command_line_flag(&mut self, st: &str) {
        let Some(mut st) = st.strip_prefix('-') else {
            return;
        };
        if let Some(s) = st.strip_prefix('-') {
            st = s;
        }
        let Some(eq) = st.find('=') else {
            self.defflags.retain(|n| n != st);
            self.defflags.push(st.to_owned());
            return;
        };
        let name = &st[..eq];
        let val = &st[eq + 1..];
        if st.contains('[') {
            return;
        }
        let (v, n) = strtod(val);
        if n == 0 || !v.is_finite() {
            self.strflags.retain(|(k, _)| k != name);
            self.strflags.push((name.to_owned(), val.to_owned()));
        } else {
            self.numflags.retain(|(k, _)| k != name);
            self.numflags.push((name.to_owned(), v));
        }
    }

    /// `GetNumFlag`
    pub(crate) fn num(&self, name: &str, def: f64) -> f64 {
        self.numflags.iter().find(|(k, _)| k == name).map_or(def, |(_, v)| *v)
    }

    /// `GetDefineFlag`
    pub(crate) fn define(&self, name: &str) -> bool {
        self.defflags.iter().any(|k| k == name)
    }

    /// `GetStringFlag` if `StringFlagDefined`.
    pub(crate) fn string(&self, name: &str) -> Option<&str> {
        self.strflags.iter().find(|(k, _)| k == name).map(|(_, v)| v.as_str())
    }
}
