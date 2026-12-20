//! Clean-room parser for Bruker JCAMP-DX style parameter files (`acqus`, `procs`, ...).
//!
//! Grammar handled (TopSpin 1.x through 4.x, XWIN-NMR 2.x):
//! * `##KEY= value` core labels and `##$KEY= value` vendor labels,
//! * `##$KEY= (0..N)` arrays whose values continue on the following lines,
//! * `<...>` strings (may contain spaces, may be empty `<>`),
//! * `$$ ...` comment lines and the terminating `##END=`.

use std::collections::BTreeMap;

use serde::Serialize;

/// One parameter value, kept as text so no precision is lost before typed access.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub enum ParamValue {
    /// A scalar value (number or `<string>` with the angle brackets removed).
    Scalar(String),
    /// An array value declared as `(lo..hi)` followed by whitespace-separated items.
    Array(Vec<String>),
}

/// An ordered set of Bruker parameters keyed by name without the `$` prefix.
#[derive(Debug, Clone, Default, PartialEq, Serialize)]
pub struct ParamSet {
    /// Raw parameters.
    pub params: BTreeMap<String, ParamValue>,
}

fn strip_brackets(s: &str) -> String {
    let t = s.trim();
    if t.len() >= 2 && t.starts_with('<') && t.ends_with('>') {
        t[1..t.len() - 1].to_string()
    } else {
        t.to_string()
    }
}

/// Split array payload text into items, keeping `<a b>` strings intact.
fn tokenize(text: &str, out: &mut Vec<String>) {
    let mut chars = text.chars().peekable();
    while let Some(&c) = chars.peek() {
        if c.is_whitespace() {
            chars.next();
        } else if c == '<' {
            let mut s = String::new();
            chars.next();
            for ch in chars.by_ref() {
                if ch == '>' {
                    break;
                }
                s.push(ch);
            }
            out.push(s);
        } else {
            let mut s = String::new();
            while let Some(&ch) = chars.peek() {
                if ch.is_whitespace() {
                    break;
                }
                s.push(ch);
                chars.next();
            }
            out.push(s);
        }
    }
}

fn is_array_decl(v: &str) -> bool {
    let t = v.trim();
    t.starts_with('(') && t.contains("..") && t.ends_with(')')
}

impl ParamSet {
    /// Parse a parameter file from text. Never fails: unknown lines are ignored.
    #[must_use]
    pub fn parse(text: &str) -> Self {
        let mut params = BTreeMap::new();
        let mut current: Option<(String, ParamValue)> = None;
        for raw_line in text.lines() {
            let line = raw_line.trim_end_matches('\r');
            if let Some(rest) = line.strip_prefix("##") {
                if let Some((k, v)) = current.take() {
                    params.insert(k, v);
                }
                let Some(eq) = rest.find('=') else { continue };
                let key = rest[..eq].trim().trim_start_matches('$').to_string();
                if key == "END" {
                    continue;
                }
                let value = rest[eq + 1..].trim();
                if is_array_decl(value) {
                    current = Some((key, ParamValue::Array(Vec::new())));
                } else {
                    current = Some((key, ParamValue::Scalar(strip_brackets(value))));
                }
            } else if line.starts_with("$$") {
                if let Some((k, v)) = current.take() {
                    params.insert(k, v);
                }
            } else if let Some((_, ParamValue::Array(items))) = current.as_mut() {
                tokenize(line, items);
            }
        }
        if let Some((k, v)) = current.take() {
            params.insert(k, v);
        }
        Self { params }
    }

    /// Raw value lookup.
    #[must_use]
    pub fn get(&self, key: &str) -> Option<&ParamValue> {
        self.params.get(key)
    }

    /// String value (angle brackets stripped). Arrays return `None`.
    #[must_use]
    pub fn get_str(&self, key: &str) -> Option<&str> {
        match self.params.get(key)? {
            ParamValue::Scalar(s) => Some(s.as_str()),
            ParamValue::Array(_) => None,
        }
    }

    /// Floating-point value.
    #[must_use]
    pub fn get_f64(&self, key: &str) -> Option<f64> {
        self.get_str(key)?.trim().parse::<f64>().ok()
    }

    /// Integer value; accepts integral floats such as `76` or `76.0`.
    #[must_use]
    pub fn get_i64(&self, key: &str) -> Option<i64> {
        let s = self.get_str(key)?.trim();
        if let Ok(v) = s.parse::<i64>() {
            return Some(v);
        }
        let f = s.parse::<f64>().ok()?;
        if f.is_finite() && f.fract() == 0.0 {
            // Values are small Bruker integers; the range check keeps the cast exact.
            if f.abs() < 9.0e15 {
                #[allow(clippy::cast_possible_truncation)]
                return Some(f as i64);
            }
        }
        None
    }

    /// Numeric array value.
    #[must_use]
    pub fn get_f64_array(&self, key: &str) -> Option<Vec<f64>> {
        match self.params.get(key)? {
            ParamValue::Array(items) => items.iter().map(|s| s.parse::<f64>().ok()).collect(),
            ParamValue::Scalar(_) => None,
        }
    }

    /// Boolean value (`yes`/`no`, `true`/`false`, `1`/`0`).
    #[must_use]
    pub fn get_bool(&self, key: &str) -> Option<bool> {
        match self.get_str(key)?.trim().to_ascii_lowercase().as_str() {
            "yes" | "true" | "1" => Some(true),
            "no" | "false" | "0" => Some(false),
            _ => None,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_scalars_arrays_strings_and_comments() {
        let text = "##TITLE= Parameter file, TopSpin 4.1.3\n##$TD= 65536\n##$NUC1= <1H>\n\
                    ##$EMPTY= <>\n$$ comment\n##$AMP= (0..3)\n100 100\n50 25\n##$GRPDLY= 76\n\
                    ##$SOLVENT= <H2O+DMSO>\n##$NUCLEI= (0..1)\n<off> <1H 2>\n##END=\n";
        let p = ParamSet::parse(text);
        assert_eq!(p.get_i64("TD"), Some(65536));
        assert_eq!(p.get_str("NUC1"), Some("1H"));
        assert_eq!(p.get_str("EMPTY"), Some(""));
        assert_eq!(p.get_f64_array("AMP"), Some(vec![100.0, 100.0, 50.0, 25.0]));
        assert_eq!(p.get_i64("GRPDLY"), Some(76));
        assert_eq!(p.get_f64("GRPDLY"), Some(76.0));
        assert_eq!(p.get_str("SOLVENT"), Some("H2O+DMSO"));
        assert_eq!(
            p.get("NUCLEI"),
            Some(&ParamValue::Array(vec!["off".into(), "1H 2".into()]))
        );
        assert!(p.get("END").is_none());
    }
}
