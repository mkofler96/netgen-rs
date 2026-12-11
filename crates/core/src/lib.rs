//! The runtime parts of ngcore (`libsrc/core`) the mesher's interface
//! exposes: the task manager with its parallel loops (`taskmanager.cpp`),
//! the profiler's timers (`profiler.cpp`), the status of a running job
//! (`statushandler.cpp`), the Paje tracer and message levels (`PrintMessage` with
//! `printmessage_importance`).
//!
//! ngcore's containers and memory helpers (`Array`, `Table`, `BitArray`,
//! `LocalHeap`, `BlockAllocator`, hash tables) are Rust's standard library
//! and the crates' own tables; its archives and Python glue live with the
//! mesh and the Python bindings. The Paje tracer (`paje_trace.cpp`) is
//! [`paje`].

pub mod paje;
pub mod profiler;
pub mod status;
pub mod taskmanager;

pub use profiler::{NgProfiler, RegionTimer, Timer};
pub use status::{get_status, pop_status, push_status, reset_status, set_stat_msg, set_thread_percent};
pub use taskmanager::{parallel_for, parallel_for_range, parallel_job, run_with_task_manager, IntRange, TaskInfo};

use std::sync::atomic::{AtomicI32, Ordering};

static IMPORTANCE: AtomicI32 = AtomicI32::new(0);

/// The level up to which messages are printed (`printmessage_importance`).
pub fn printmessage_importance() -> i32 {
    IMPORTANCE.load(Ordering::Relaxed)
}

/// Sets the level up to which messages are printed.
pub fn set_printmessage_importance(level: i32) {
    IMPORTANCE.store(level, Ordering::Relaxed);
}

/// Prints `msg` if `level` is at most the importance (`PrintMessage`),
/// indented by `2 * (level - 1)` blanks like upstream; returns whether it
/// was printed.
pub fn print_message(level: i32, msg: &str) -> bool {
    if level > printmessage_importance() {
        return false;
    }
    let indent = " ".repeat((2 * (level.max(1) - 1)) as usize);
    println!("{indent}{msg}");
    true
}
