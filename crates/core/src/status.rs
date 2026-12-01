//! The status of a running job (`multithread`, `PushStatus`, `PopStatus`,
//! `SetThreadPercent`, `GetStatus` of `statushandler.cpp`): a stack of
//! messages with their progress, shared by all threads.

use std::sync::Mutex;

/// The running job's state (`multithreadt`).
#[derive(Clone, Debug, PartialEq)]
pub struct MultiThread {
    /// The current message (`task`).
    pub task: String,
    /// Progress in percent (`percent`).
    pub percent: f64,
    /// Whether the job should stop (`terminate`).
    pub terminate: bool,
    /// Whether a job is running (`running`).
    pub running: bool,
}

struct State {
    mt: MultiThread,
    msg: Vec<String>,
    percent: Vec<f64>,
}

static STATE: Mutex<State> = Mutex::new(State {
    mt: MultiThread { task: String::new(), percent: 0.0, terminate: false, running: false },
    msg: Vec::new(),
    percent: Vec::new(),
});

fn state() -> std::sync::MutexGuard<'static, State> {
    STATE.lock().unwrap_or_else(std::sync::PoisonError::into_inner)
}

/// A copy of the job's state.
pub fn multithread() -> MultiThread {
    state().mt.clone()
}

/// Sets whether the job should stop.
pub fn set_terminate(t: bool) {
    state().mt.terminate = t;
}

/// Sets whether a job is running.
pub fn set_running(r: bool) {
    state().mt.running = r;
}

/// Clears the stacks; the message becomes "idle" and the progress 100
/// (`ResetStatus`).
pub fn reset_status() {
    let mut s = state();
    s.mt.task = "idle".into();
    s.msg.clear();
    s.percent.clear();
    s.mt.percent = 100.0;
}

/// Starts a step with message `msg` at 0 percent (`PushStatus`).
pub fn push_status(msg: &str) {
    let mut s = state();
    s.msg.push(msg.to_owned());
    s.mt.task = msg.to_owned();
    s.percent.push(0.0);
}

/// Ends the current step: the message and progress of the step below come
/// back (`PopStatus`); does nothing without a step.
pub fn pop_status() {
    let mut s = state();
    if s.msg.is_empty() {
        return;
    }
    s.mt.task = if s.msg.len() > 1 { s.msg[s.msg.len() - 2].clone() } else { String::new() };
    s.msg.pop();
    s.percent.pop();
    s.mt.percent = s.percent.last().copied().unwrap_or(100.0);
}

/// Sets the message (`SetStatMsg`).
pub fn set_stat_msg(msg: &str) {
    state().mt.task = msg.to_owned();
}

/// Sets the current step's progress (`SetThreadPercent`).
pub fn set_thread_percent(percent: f64) {
    let mut s = state();
    s.mt.percent = percent;
    if let Some(p) = s.percent.last_mut() {
        *p = percent;
    }
}

/// The current message and progress (`GetStatus`): the top step's, else
/// the message set ("idle" if none) and the job's progress.
pub fn get_status() -> (String, f64) {
    let s = state();
    let percent = s.percent.last().copied().unwrap_or(s.mt.percent);
    let msg = match s.msg.last() {
        Some(m) => m.clone(),
        None if !s.mt.task.is_empty() => s.mt.task.clone(),
        None => "idle".into(),
    };
    (msg, percent)
}
