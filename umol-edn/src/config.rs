//! Parser configuration.

use std::fmt;
use std::sync::Arc;

use crate::edn::Edn;
use crate::error::ParseError;

/// How the tree reader handles equal map keys. Sets always reject duplicates.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum DuplicateKeyPolicy {
    /// Reject the repeated key at its starting byte.
    #[default]
    Error,
    /// Keep the first key and replace its value on each repetition.
    LastWins,
}

/// A tag reader transforms the parsed value after a tag into an `Edn` value.
///
/// The reader returns callback errors unchanged, including any byte offset
/// supplied by the callback. Skipping a form never invokes a callback.
///
/// The callback receives the payload alone and its result replaces the
/// entire tagged form. Cloned configurations share callbacks.
pub type TagFn = Arc<dyn for<'a> Fn(Edn<'a>) -> Result<Edn<'a>, ParseError> + Send + Sync>;

/// Custom tag readers, initially empty.
///
/// Reading `#inst` requires `jiff` and reading `#uuid` requires `uuid`,
/// even with a registered reader. For these tags the parser validates
/// the string before calling the reader with the original payload.
/// Without a reader it preserves the tag and payload in [`Edn::Tagged`].
/// Discarded forms never invoke these readers.
#[derive(Clone, Default)]
pub struct TagReaders {
    readers: Vec<(Box<str>, TagFn)>,
}

impl fmt::Debug for TagReaders {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("TagReaders")
            .field(
                "tags",
                &self.readers.iter().map(|(k, _)| k).collect::<Vec<_>>(),
            )
            .finish()
    }
}

impl TagReaders {
    /// Create a registry with no readers.
    pub fn empty() -> Self {
        Self::default()
    }

    /// Register or replace the reader for a tag name without `#`.
    pub fn insert(&mut self, tag: impl Into<String>, f: TagFn) {
        let tag: String = tag.into();
        if let Some(entry) = self.readers.iter_mut().find(|(k, _)| **k == *tag) {
            entry.1 = f;
        } else {
            self.readers.push((tag.into_boxed_str(), f));
        }
    }

    /// Return `None` if the name has no registered reader. Built-in validation
    /// runs independently of this registry.
    pub fn get(&self, tag: &str) -> Option<&TagFn> {
        self.readers
            .iter()
            .find(|(k, _)| &**k == tag)
            .map(|(_, f)| f)
    }
}

/// Parser configuration.
///
/// For *output* configuration (pretty-print width, map sorting, indentation),
/// see [`crate::FormatConfig`].
#[derive(Clone, Debug, Default)]
pub struct ParseConfig {
    /// Policy for repeated keys in a map. Defaults to rejection.
    pub duplicate_keys: DuplicateKeyPolicy,
    /// Callbacks for interpreted tagged forms. Empty by default.
    pub tag_readers: TagReaders,
    /// Allow unqualified user tags such as `#Variant`. By default, only
    /// `#inst` and `#uuid` may omit a namespace, even with a registered
    /// reader. This option leaves feature requirements and built-in
    /// validation unchanged.
    pub allow_unqualified_user_tags: bool,
}
