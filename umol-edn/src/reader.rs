//! Public read API: read_string, read_all, Reader iterator.

use std::sync::OnceLock;

use crate::config::ParseConfig;
use crate::edn::Edn;
use crate::error::EdnError;
use crate::parser::{parse_all, parse_next, parse_value_strict, ParseContext};

pub(crate) fn default_config() -> &'static ParseConfig {
    static CONFIG: OnceLock<ParseConfig> = OnceLock::new();
    CONFIG.get_or_init(ParseConfig::default)
}

/// Parse a single EDN value from a string, rejecting trailing content.
pub fn read_string<'a>(input: &'a str) -> Result<Edn<'a>, EdnError> {
    parse_value_strict(input, default_config()).map_err(Into::into)
}

/// Parse a single EDN value with custom config, rejecting trailing content.
pub fn read_string_with<'a>(input: &'a str, config: &ParseConfig) -> Result<Edn<'a>, EdnError> {
    parse_value_strict(input, config).map_err(Into::into)
}

/// Parse all EDN values from a string.
pub fn read_all<'a>(input: &'a str) -> Result<Vec<Edn<'a>>, EdnError> {
    parse_all(input, default_config()).map_err(Into::into)
}

/// Parse all EDN values with custom config.
pub fn read_all_with<'a>(input: &'a str, config: &ParseConfig) -> Result<Vec<Edn<'a>>, EdnError> {
    parse_all(input, config).map_err(Into::into)
}

/// Streaming iterator over EDN values in a string.
///
/// A parse error is reported once and ends iteration. Byte offsets refer
/// to the original input, including all preceding forms.
pub struct Reader<'a> {
    input: &'a str,
    pos: usize,
    config: ParseConfig,
}

impl<'a> Reader<'a> {
    pub fn new(input: &'a str) -> Self {
        Self::with_config(input, ParseConfig::default())
    }

    pub fn with_config(input: &'a str, config: ParseConfig) -> Self {
        Reader {
            input,
            pos: 0,
            config,
        }
    }
}

impl<'a> Iterator for Reader<'a> {
    type Item = Result<Edn<'a>, EdnError>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.pos == self.input.len() {
            return None;
        }
        match parse_next(self.input, &mut self.pos, ParseContext::new(&self.config)) {
            Ok(value) => value.map(Ok),
            Err(e) => {
                self.pos = self.input.len();
                Some(Err(e.into()))
            }
        }
    }
}
