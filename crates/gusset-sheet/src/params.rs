//! Parameters: a part's named numbers. Any number in a part may be written
//! as `"=expr"` over them; an assembly sets them per instance.

use crate::spec::PartSpec;
use crate::SheetError;
use serde_json::Value;
use std::collections::BTreeMap;

/// What went wrong reading a part, as plain text (`spec: ...` for JSON
/// that doesn't fit the format).
pub fn message(e: SheetError) -> String {
    match e {
        SheetError::Invalid(m) => m,
        e => e.to_string(),
    }
}

/// A part from JSON text, its expressions worked out with the defaults.
pub fn part_from_str(text: &str) -> Result<PartSpec, SheetError> {
    let value: Value = serde_json::from_str(text).map_err(invalid)?;
    if !has_expressions(&value) {
        // Straight from the text, so an error names its line.
        return serde_json::from_str(text).map_err(invalid);
    }
    part_from_value(value, &BTreeMap::new())
}

/// A part from JSON, with `given` replacing its parameters' defaults.
pub fn part_from_value(
    mut value: Value,
    given: &BTreeMap<String, f64>,
) -> Result<PartSpec, SheetError> {
    let mut params: BTreeMap<String, f64> = match value.get("params") {
        Some(p) => serde_json::from_value(p.clone())
            .map_err(|e| SheetError::Invalid(format!("params: {e}")))?,
        None => BTreeMap::new(),
    };
    for (name, v) in given {
        *params
            .get_mut(name)
            .ok_or_else(|| SheetError::Invalid(format!("the part has no parameter `{name}`")))? =
            *v;
    }
    if let Some(p) = value.get_mut("params") {
        *p = serde_json::to_value(&params).unwrap();
    }
    substitute(&mut value, &params)?;
    serde_json::from_value(value).map_err(invalid)
}

fn invalid(e: serde_json::Error) -> SheetError {
    SheetError::Invalid(format!("spec: {e}"))
}

fn has_expressions(value: &Value) -> bool {
    match value {
        Value::String(s) => s.starts_with('='),
        Value::Array(items) => items.iter().any(has_expressions),
        Value::Object(map) => map.values().any(has_expressions),
        _ => false,
    }
}

fn substitute(value: &mut Value, params: &BTreeMap<String, f64>) -> Result<(), SheetError> {
    match value {
        Value::String(s) if s.starts_with('=') => {
            let v = eval(&s[1..], |name| params.get(name).copied())
                .map_err(|e| SheetError::Invalid(format!("`{s}`: {e}")))?;
            *value = number(v);
        }
        Value::Array(items) => items.iter_mut().try_for_each(|v| substitute(v, params))?,
        Value::Object(map) => map.values_mut().try_for_each(|v| substitute(v, params))?,
        _ => {}
    }
    Ok(())
}

// A whole result as an integer, so counts can be expressions too.
fn number(v: f64) -> Value {
    if v.fract() == 0.0 && v.abs() < 9e15 {
        Value::from(v as i64)
    } else {
        Value::from(v)
    }
}

/// The part's JSON Schema, every number allowed as an `"=expr"` too.
pub fn schema() -> schemars::Schema {
    let mut schema = schemars::schema_for!(PartSpec);
    let map = schema.as_object_mut().unwrap();
    map.values_mut().for_each(allow_expressions);
    map["properties"]["params"]["additionalProperties"] = serde_json::json!({ "type": "number" });
    schema
}

fn allow_expressions(value: &mut Value) {
    let Value::Object(map) = value else {
        if let Value::Array(items) = value {
            items.iter_mut().for_each(allow_expressions);
        }
        return;
    };
    let numeric = |t: &Value| t == "number" || t == "integer";
    match map.get_mut("type") {
        Some(t) if numeric(t) => *t = Value::from(vec![t.clone(), "string".into()]),
        Some(Value::Array(types)) if types.iter().any(numeric) => types.push("string".into()),
        _ => {}
    }
    if map
        .get("type")
        .is_some_and(|t| t.as_array().is_some_and(|a| a.iter().any(numeric)))
    {
        map.insert("pattern".into(), "^=".into());
    }
    map.values_mut().for_each(allow_expressions);
}

/// Works out `+ - * /` and brackets over numbers and names.
pub fn eval(text: &str, value_of: impl Fn(&str) -> Option<f64>) -> Result<f64, String> {
    let mut p = Parser {
        chars: text.chars().filter(|c| !c.is_whitespace()).collect(),
        at: 0,
        value_of: &value_of,
    };
    let v = p.sum()?;
    match p.peek() {
        None if v.is_finite() => Ok(v),
        None => Err("divides by zero".into()),
        Some(c) => Err(format!("unexpected `{c}`")),
    }
}

struct Parser<'a> {
    chars: Vec<char>,
    at: usize,
    value_of: &'a dyn Fn(&str) -> Option<f64>,
}

impl Parser<'_> {
    fn peek(&self) -> Option<char> {
        self.chars.get(self.at).copied()
    }

    fn take(&mut self, c: char) -> bool {
        let found = self.peek() == Some(c);
        self.at += found as usize;
        found
    }

    fn sum(&mut self) -> Result<f64, String> {
        let mut v = self.product()?;
        loop {
            if self.take('+') {
                v += self.product()?;
            } else if self.take('-') {
                v -= self.product()?;
            } else {
                return Ok(v);
            }
        }
    }

    fn product(&mut self) -> Result<f64, String> {
        let mut v = self.factor()?;
        loop {
            if self.take('*') {
                v *= self.factor()?;
            } else if self.take('/') {
                v /= self.factor()?;
            } else {
                return Ok(v);
            }
        }
    }

    fn factor(&mut self) -> Result<f64, String> {
        if self.take('-') {
            return Ok(-self.factor()?);
        }
        if self.take('(') {
            let v = self.sum()?;
            return if self.take(')') {
                Ok(v)
            } else {
                Err("a `(` is not closed".into())
            };
        }
        let start = self.at;
        let word = |c: char| c.is_alphanumeric() || c == '_' || c == '.';
        while self.peek().is_some_and(word) {
            self.at += 1;
        }
        let token: String = self.chars[start..self.at].iter().collect();
        match token.chars().next() {
            None => Err(match self.peek() {
                Some(c) => format!("unexpected `{c}`"),
                None => "ends too soon".into(),
            }),
            Some(c) if c.is_ascii_digit() || c == '.' => token
                .parse()
                .map_err(|_| format!("`{token}` is not a number")),
            _ => (self.value_of)(&token).ok_or_else(|| format!("unknown name `{token}`")),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn calc(text: &str) -> Result<f64, String> {
        eval(text, |name| match name {
            "w" => Some(800.0),
            "L_2" => Some(2.5),
            _ => None,
        })
    }

    #[test]
    fn expressions_keep_the_usual_order() {
        assert_eq!(calc("w - 2*(10 + 5)"), Ok(770.0));
        assert_eq!(calc("-w/4+L_2"), Ok(-197.5));
        assert_eq!(calc("1.2.3"), Err("`1.2.3` is not a number".into()));
        assert_eq!(calc("w+d"), Err("unknown name `d`".into()));
        assert_eq!(calc("(w"), Err("a `(` is not closed".into()));
        assert_eq!(calc("w)"), Err("unexpected `)`".into()));
        assert_eq!(calc("w/0"), Err("divides by zero".into()));
        assert_eq!(calc("w*"), Err("ends too soon".into()));
    }

    const SHELF: &str = r#"{ "id": "shelf", "thickness": 1.5, "bend_radius": 1.5, "k_factor": 0.4,
        "params": { "w": 800, "d": 400 },
        "base": { "outline": [[0,0],["=w",0],["=w","=d"],[0,"=d"]],
                  "holes": [{ "center": ["=w/2", "=d/2"], "diameter": 10 }] } }"#;

    #[test]
    fn a_part_takes_its_defaults_or_given_values() {
        let part = part_from_str(SHELF).unwrap();
        assert_eq!(part.params["w"], 800.0);
        let given = BTreeMap::from([("w".to_string(), 600.0)]);
        let part = part_from_value(serde_json::from_str(SHELF).unwrap(), &given).unwrap();
        assert_eq!(part.params["w"], 600.0);
        let json = serde_json::to_value(&part).unwrap();
        assert_eq!(
            json["base"]["outline"][2],
            serde_json::json!([600.0, 400.0])
        );
        assert_eq!(
            json["base"]["holes"][0]["center"],
            serde_json::json!([300.0, 200.0])
        );
    }

    #[test]
    fn a_wrong_name_is_refused() {
        let given = BTreeMap::from([("h".to_string(), 1.0)]);
        let err = part_from_value(serde_json::from_str(SHELF).unwrap(), &given).unwrap_err();
        assert!(matches!(err, SheetError::Invalid(m) if m == "the part has no parameter `h`"));
        let err = part_from_str(&SHELF.replace("\"=w/2\"", "\"=t/2\"")).unwrap_err();
        assert!(matches!(err, SheetError::Invalid(m) if m == "`=t/2`: unknown name `t`"));
    }
}
