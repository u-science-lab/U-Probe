use std::fmt;
use std::process::ExitStatus;
use std::time::Duration;

/// Everything that can go wrong with the registry or with a running plugin.
#[derive(Debug)]
pub enum PluginError {
    /// The name is not in the user's registry.
    NotRegistered { name: String },
    /// A file or process operation failed.
    Io {
        context: String,
        source: std::io::Error,
    },
    /// The registry file or a registration request is not usable.
    Config { message: String },
    /// The executable or one of the recorded files differs from what was registered.
    HashChanged { plugin: String, path: String },
    /// The plugin broke the wire protocol (bad JSON, wrong id, bad handshake).
    Protocol { plugin: String, message: String },
    /// No answer within the per-request timeout; the plugin was killed.
    Timeout {
        plugin: String,
        request: String,
        after: Duration,
    },
    /// The plugin exited or closed its standard output while a request was open.
    Exited {
        plugin: String,
        status: Option<ExitStatus>,
    },
    /// The plugin answered `{"ok":false,"error":…}`.
    Failed {
        plugin: String,
        request: String,
        message: String,
    },
    /// A request or a well-formed response violates the contract of the function.
    Invalid {
        plugin: String,
        /// `measure` or `step`.
        kind: &'static str,
        function: String,
        message: String,
    },
}

impl fmt::Display for PluginError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            PluginError::NotRegistered { name } => write!(
                f,
                "plugin `{name}` is not registered; register it with `uprobe-upl plugin add {name} -- COMMAND [ARGS…]`"
            ),
            PluginError::Io { context, source } => write!(f, "{context}: {source}"),
            PluginError::Config { message } => f.write_str(message),
            PluginError::HashChanged { plugin, path } => write!(
                f,
                "plugin `{plugin}`: `{path}` has changed since registration; run `uprobe-upl plugin add {plugin} -- COMMAND [ARGS…]` again"
            ),
            PluginError::Protocol { plugin, message } => {
                write!(f, "plugin `{plugin}`: protocol error: {message}")
            }
            PluginError::Timeout {
                plugin,
                request,
                after,
            } => write!(
                f,
                "plugin `{plugin}`: no answer to {request} within {} s; the plugin was killed",
                after.as_secs_f64()
            ),
            PluginError::Exited { plugin, status } => match status {
                Some(status) => write!(
                    f,
                    "plugin `{plugin}` exited before answering ({status})"
                ),
                None => write!(f, "plugin `{plugin}` exited before answering"),
            },
            PluginError::Failed {
                plugin,
                request,
                message,
            } => write!(f, "plugin `{plugin}`, {request}: {message}"),
            PluginError::Invalid {
                plugin,
                kind,
                function,
                message,
            } => write!(f, "plugin `{plugin}`, {kind} `{function}`: {message}"),
        }
    }
}

impl std::error::Error for PluginError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            PluginError::Io { source, .. } => Some(source),
            _ => None,
        }
    }
}

pub(crate) fn io_error(context: impl Into<String>, source: std::io::Error) -> PluginError {
    PluginError::Io {
        context: context.into(),
        source,
    }
}

pub(crate) fn config_error(message: impl Into<String>) -> PluginError {
    PluginError::Config {
        message: message.into(),
    }
}
