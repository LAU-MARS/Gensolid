//! Native STEP assembly viewer. No browser, HTTP server or JSON bridge.
#![cfg_attr(all(windows, not(debug_assertions)), windows_subsystem = "windows")]
mod app;
mod document;
mod graphics;
mod metrics;
mod ui;

use app::Application;
use gensolid_core::{Error, Result};
use std::path::PathBuf;
use winit::event_loop::EventLoop;

fn main() -> Result<()> {
    let result = run();
    #[cfg(all(windows, not(debug_assertions)))]
    if let Err(e) = &result {
        rfd::MessageDialog::new()
            .set_title("Gensolid")
            .set_level(rfd::MessageLevel::Error)
            .set_description(e.to_string())
            .show();
    }
    result
}

fn run() -> Result<()> {
    let mut args = std::env::args_os().skip(1);
    let path = args.next().map(PathBuf::from);
    if args.next().is_some() {
        return Err(Error::invalid_argument(
            "usage: gensolid-viewer-native [file.step]",
        ));
    }
    let events = EventLoop::with_user_event()
        .build()
        .map_err(|e| Error::internal(e.to_string()))?;
    let mut app = Application::new(events.create_proxy(), path);
    events
        .run_app(&mut app)
        .map_err(|e| Error::internal(e.to_string()))?;
    app.finish()
}
