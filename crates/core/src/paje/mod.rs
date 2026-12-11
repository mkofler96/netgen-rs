//! The Paje tracer (`paje_trace.cpp`): while tracing, the profiler's
//! timers and the task manager's jobs record time-stamped events, written
//! as a Paje trace (`<name>.trace`, viewable in ViTE or Paje) and as a
//! sunburst chart of the timers (`<name>.html`).
//!
//! As upstream: timers started on the main thread are timer events, on
//! worker threads tasks of their thread; jobs of a running task manager
//! are job events; an event limit per list stops tracing. Differences:
//! the entity colours hash the names with FNV-1a instead of the C++
//! library's `std::hash`; thread links, memory events, GPU events and the
//! MPI gathering of other ranks' events are not recorded.

use std::io::{self, Write};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::Mutex;
use std::time::Instant;

use crate::profiler::NgProfiler;

/// The type definitions every trace file starts with (upstream's
/// `header`).
pub const HEADER: &str = include_str!("header.txt");

const PAJE_DEFINE_CONTAINER_TYPE: i32 = 0;
const PAJE_DEFINE_VARIABLE_TYPE: i32 = 1;
const PAJE_DEFINE_STATE_TYPE: i32 = 2;
const PAJE_DEFINE_EVENT_TYPE: i32 = 3;
const PAJE_DEFINE_ENTITY_VALUE: i32 = 5;
const PAJE_CREATE_CONTAINER: i32 = 6;
const PAJE_ADD_VARIABLE: i32 = 9;
const PAJE_SUB_VARIABLE: i32 = 10;
const PAJE_PUSH_STATE: i32 = 12;
const PAJE_POP_STATE: i32 = 13;

/// A task's kind (`Task::ID_*`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TaskKind {
    /// A plain region (`ID_NONE`).
    None,
    /// A job's task (`ID_JOB`).
    Job,
    /// A timer on a worker thread (`ID_TIMER`).
    Timer,
}

#[derive(Clone, Debug)]
struct Job {
    name: String,
    start: u64,
    stop: u64,
}

#[derive(Clone, Copy, Debug)]
struct Task {
    thread: usize,
    id: usize,
    kind: TaskKind,
    value: i64,
    time: u64,
    is_start: bool,
}

#[derive(Clone, Copy, Debug)]
struct TimerEvent {
    time: u64,
    timer: i64,
    thread: usize,
    value: i64,
    is_start: bool,
}

/// A user event: a named interval in a user container (`UserEvent`).
#[derive(Clone, Debug, Default)]
pub struct UserEvent {
    /// Start, in nanoseconds since tracing started.
    pub t_start: u64,
    /// End, in nanoseconds since tracing started.
    pub t_end: u64,
    /// The text shown.
    pub data: String,
    /// The container (from [`add_user_container`]).
    pub container: usize,
    /// An id.
    pub id: i32,
}

struct Trace {
    name: String,
    start: Instant,
    end: u64,
    nthreads: usize,
    enabled: bool,
    max_events: usize,
    trace_threads: bool,
    trace_thread_counter: bool,
    write_paje: bool,
    jobs: Vec<Job>,
    tasks: Vec<Vec<Task>>,
    timer_events: Vec<TimerEvent>,
    user_events: Vec<UserEvent>,
    user_containers: Vec<(String, Option<usize>)>,
}

static TRACING: AtomicBool = AtomicBool::new(false);
static TRACE: Mutex<Option<Trace>> = Mutex::new(None);

fn trace() -> std::sync::MutexGuard<'static, Option<Trace>> {
    TRACE.lock().unwrap_or_else(std::sync::PoisonError::into_inner)
}

/// Starts tracing for `nthreads` threads into files named `name`
/// (`PajeTrace (nthreads, name)`; upstream's default name is `ng<pid>`).
pub fn start_tracing(nthreads: usize, name: &str) {
    *trace() = Some(Trace {
        name: name.to_owned(),
        start: Instant::now(),
        end: 0,
        nthreads: nthreads.max(1),
        enabled: true,
        // upstream: the file size limit over the event size
        max_events: 1024 * 1024 * 256 / 32 / nthreads.max(1),
        trace_threads: true,
        trace_thread_counter: false,
        write_paje: true,
        jobs: Vec::new(),
        tasks: vec![Vec::new(); nthreads.max(1)],
        timer_events: Vec::new(),
        user_events: Vec::new(),
        user_containers: Vec::new(),
    });
    TRACING.store(true, Ordering::Release);
}

/// Whether events are recorded.
pub fn is_tracing() -> bool {
    TRACING.load(Ordering::Acquire)
}

fn now(t: &Trace) -> u64 {
    t.start.elapsed().as_nanos() as u64
}

fn record(f: impl FnOnce(&mut Trace, u64)) {
    if !is_tracing() {
        return;
    }
    if let Some(t) = trace().as_mut() {
        if t.enabled {
            let time = now(t);
            f(t, time);
        }
    }
}

/// Stops recording, keeping what was recorded (`StopTracing`).
pub fn stop_tracing() {
    if let Some(t) = trace().as_mut() {
        t.enabled = false;
        t.end = now(t);
    }
    TRACING.store(false, Ordering::Release);
}

/// Sets whether worker threads' tasks are drawn (`SetTraceThreads`).
pub fn set_trace_threads(on: bool) {
    if let Some(t) = trace().as_mut() {
        t.trace_threads = on;
    }
}

/// Sets whether the number of active threads is traced
/// (`SetTraceThreadCounter`).
pub fn set_trace_thread_counter(on: bool) {
    if let Some(t) = trace().as_mut() {
        t.trace_thread_counter = on;
    }
}

/// Sets whether [`write`] writes the Paje file (`SetWritePajeFile`).
pub fn set_write_paje_file(on: bool) {
    if let Some(t) = trace().as_mut() {
        t.write_paje = on;
    }
}

/// A user container named `name` under `parent`; the same name and parent
/// give the same container (`AddUserContainer`).
pub fn add_user_container(name: &str, parent: Option<usize>) -> usize {
    let mut g = trace();
    let Some(t) = g.as_mut() else { return 0 };
    let key = (name.to_owned(), parent);
    if let Some(i) = t.user_containers.iter().position(|c| *c == key) {
        return i;
    }
    t.user_containers.push(key);
    t.user_containers.len() - 1
}

/// Records a user event (`AddUserEvent`).
pub fn add_user_event(ev: UserEvent) {
    record(|t, _| {
        if t.user_events.len() == t.max_events {
            t.enabled = false;
            return;
        }
        t.user_events.push(ev);
    });
}

/// A timer's start or stop on `thread` (`Timer::Start`/`Stop`).
pub(crate) fn timer_event(timer: usize, thread: usize, value: i64, is_start: bool) {
    record(|t, time| {
        if thread == 0 {
            if t.timer_events.len() == t.max_events {
                t.enabled = false;
                return;
            }
            t.timer_events.push(TimerEvent { time, timer: timer as i64, thread: 0, value, is_start });
        } else {
            push_task(t, Task { thread, id: timer, kind: TaskKind::Timer, value, time, is_start });
        }
    });
}

fn push_task(t: &mut Trace, task: Task) {
    if !t.trace_threads && !t.trace_thread_counter {
        return;
    }
    if task.thread >= t.tasks.len() {
        t.tasks.resize(task.thread + 1, Vec::new());
        t.nthreads = t.tasks.len();
    }
    if t.tasks[task.thread].len() == t.max_events {
        t.enabled = false;
        return;
    }
    t.tasks[task.thread].push(task);
}

/// A job starts (`StartJob`); returns its number (1-based, 0 if not
/// recorded).
pub(crate) fn start_job(name: &str) -> usize {
    let mut nr = 0;
    record(|t, time| {
        if t.jobs.len() == t.max_events {
            t.enabled = false;
            return;
        }
        t.jobs.push(Job { name: name.to_owned(), start: time, stop: time });
        nr = t.jobs.len();
    });
    nr
}

/// Job `nr` stops (`StopJob`).
pub(crate) fn stop_job(nr: usize) {
    if nr == 0 {
        return;
    }
    record(|t, time| {
        if let Some(j) = t.jobs.get_mut(nr - 1) {
            j.stop = time;
        }
    });
}

/// A task of job `job` on `thread` starts or stops (`StartTask`/`StopTask`
/// with `ID_JOB`).
pub(crate) fn job_task(thread: usize, job: usize, task_nr: usize, is_start: bool) {
    if job == 0 {
        return;
    }
    record(|t, time| {
        push_task(t, Task { thread, id: job, kind: TaskKind::Job, value: task_nr as i64, time, is_start });
    });
}

/// `printf("%.<prec>g")`.
pub(crate) fn fmt_g(x: f64, prec: usize) -> String {
    if x == 0.0 {
        return if x.is_sign_negative() { "-0".into() } else { "0".into() };
    }
    if !x.is_finite() {
        return if x.is_nan() {
            "nan".into()
        } else if x > 0.0 {
            "inf".into()
        } else {
            "-inf".into()
        };
    }
    let prec = prec.max(1);
    let e = format!("{:.*e}", prec - 1, x);
    let (mant, exp) = e.split_once('e').unwrap_or((&e, "0"));
    let exp: i32 = exp.parse().unwrap_or(0);
    let trim = |s: String| {
        if s.contains('.') {
            s.trim_end_matches('0').trim_end_matches('.').to_owned()
        } else {
            s
        }
    };
    if exp < -4 || exp >= prec as i32 {
        let m = trim(mant.to_owned());
        format!("{m}e{}{:02}", if exp < 0 { '-' } else { '+' }, exp.abs())
    } else {
        trim(format!("{:.*}", (prec as i32 - 1 - exp).max(0) as usize, x))
    }
}

fn hue2rgb(x: f64) -> (f64, f64, f64) {
    let d = 1.0 / 6.0;
    if x < d {
        (1.0, 6.0 * x, 0.0)
    } else if x < 2.0 * d {
        (1.0 - 6.0 * (x - d), 1.0, 0.0)
    } else if x < 3.0 * d {
        (0.0, 1.0, 6.0 * (x - 2.0 * d))
    } else if x < 4.0 * d {
        (0.0, 1.0 - 6.0 * (x - 3.0 * d), 1.0)
    } else if x < 5.0 * d {
        (6.0 * (x - 4.0 * d), 0.0, 1.0)
    } else {
        (1.0, 0.0, 1.0 - 6.0 * (x - 5.0 * d))
    }
}

fn name_hash(s: &str) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for b in s.bytes() {
        h ^= u64::from(b);
        h = h.wrapping_mul(0x0100_0000_01b3);
    }
    h
}

/// The Paje file being written (`PajeFile`).
struct PajeFile {
    out: Vec<u8>,
    events: Vec<String>,
    alias: i32,
}

fn ms(t: u64) -> String {
    fmt_g(t as f64 * 1e-6, 15)
}

impl PajeFile {
    fn new() -> Self {
        Self { out: HEADER.as_bytes().to_vec(), events: Vec::new(), alias: 0 }
    }

    fn line(&mut self, s: String) {
        self.out.extend_from_slice(s.as_bytes());
    }

    fn define_container_type(&mut self, parent: i32, name: &str) -> i32 {
        self.alias += 1;
        let a = self.alias;
        if parent != 0 {
            self.line(format!("{PAJE_DEFINE_CONTAINER_TYPE}\ta{a}\ta{parent}\t\"{name}\"\n"));
        } else {
            self.line(format!("{PAJE_DEFINE_CONTAINER_TYPE}\ta{a}\t{parent}\t\"{name}\"\n"));
        }
        a
    }

    fn define_variable_type(&mut self, container: i32, name: &str) -> i32 {
        self.alias += 1;
        let a = self.alias;
        self.line(format!("{PAJE_DEFINE_VARIABLE_TYPE}\ta{a}\ta{container}\t\"{name}\"\t\"1.0 1.0 1.0\"\n"));
        a
    }

    fn define_state_type(&mut self, typ: i32, name: &str) -> i32 {
        self.alias += 1;
        let a = self.alias;
        self.line(format!("{PAJE_DEFINE_STATE_TYPE}\ta{a}\ta{typ}\t\"{name}\"\n"));
        a
    }

    fn define_memory_event_type(&mut self, container: i32) {
        self.line(format!("{PAJE_DEFINE_EVENT_TYPE}\tM\ta{container}\t\"memory\"\t\"1.0 1.0 1.0\"\n"));
    }

    fn define_entity_value(&mut self, typ: i32, name: &str) -> i32 {
        let mut h = name_hash(name);
        h ^= h >> 32;
        let hue = f64::from(h as u32) / f64::from(u32::MAX);
        self.alias += 1;
        let a = self.alias;
        let (r, g, b) = hue2rgb(hue);
        self.line(format!(
            "{PAJE_DEFINE_ENTITY_VALUE}\ta{a}\ta{typ}\t\"{name}\"\t\"{} {} {}\"\n",
            fmt_g(r, 15),
            fmt_g(g, 15),
            fmt_g(b, 15)
        ));
        a
    }

    fn create_container(&mut self, typ: i32, parent: i32, name: &str) -> i32 {
        self.alias += 1;
        let a = self.alias;
        if parent != 0 {
            self.line(format!("{PAJE_CREATE_CONTAINER}\t0\ta{a}\ta{typ}\ta{parent}\t\"{name}\"\n"));
        } else {
            self.line(format!("{PAJE_CREATE_CONTAINER}\t0\ta{a}\ta{typ}\t{parent}\t\"{name}\"\n"));
        }
        a
    }

    fn push_state(&mut self, time: u64, typ: i32, container: i32, value: i32, id: i64, alias: bool) {
        let v = if alias { format!("a{value}") } else { value.to_string() };
        self.events.push(format!("{PAJE_PUSH_STATE}\t{}\ta{typ}\ta{container}\t{v}\t{id}\n", ms(time)));
    }

    fn push_state_str(&mut self, time: u64, typ: i32, container: i32, value: &str, id: i64) {
        self.events.push(format!("{PAJE_PUSH_STATE}\t{}\ta{typ}\ta{container}\t\"{value}\"\t{id}\n", ms(time)));
    }

    fn pop_state(&mut self, time: u64, typ: i32, container: i32) {
        self.events.push(format!("{PAJE_POP_STATE}\t{}\ta{typ}\ta{container}\n", ms(time)));
    }

    fn variable(&mut self, add: bool, time: u64, typ: i32, container: i32, v: f64) {
        let code = if add { PAJE_ADD_VARIABLE } else { PAJE_SUB_VARIABLE };
        self.events.push(format!("{code}\t{}\ta{typ}\ta{container}\t{}\n", ms(time), fmt_g(v, 15)));
    }

    fn finish(mut self) -> Vec<u8> {
        for e in std::mem::take(&mut self.events) {
            self.line(e);
        }
        self.out
    }
}

fn timer_name(id: i64) -> String {
    usize::try_from(id).map(NgProfiler::name).unwrap_or_default()
}

/// The trace in Paje's format (`WritePajeFile`), `None` without events.
fn paje_text(t: &Trace) -> Option<Vec<u8>> {
    let n_events =
        t.jobs.len() + t.timer_events.len() + t.user_events.len() + t.tasks.iter().map(Vec::len).sum::<usize>();
    if n_events == 0 {
        return None;
    }
    let end = if t.end > 0 { t.end } else { now(t) };
    let mut paje = PajeFile::new();
    let ct_tm = paje.define_container_type(0, "Task Manager");
    let ct_node = paje.define_container_type(ct_tm, "Node");
    let ct_thread = paje.define_container_type(ct_tm, "Thread");
    let ct_timer = ct_thread;
    let ct_jobs = paje.define_container_type(ct_tm, "Jobs");
    let st_job = paje.define_state_type(ct_jobs, "Job");
    let st_task = paje.define_state_type(ct_thread, "Task");
    let st_timer = paje.define_state_type(ct_timer, "Timer state");
    paje.define_memory_event_type(ct_thread);
    let vt_active = if t.trace_thread_counter { paje.define_variable_type(ct_jobs, "Active threads") } else { 0 };
    let c_tm = paje.create_container(ct_tm, 0, "The task manager");
    let mut user_aliases: std::collections::BTreeMap<usize, i32> = std::collections::BTreeMap::new();
    if !t.user_events.is_empty() {
        for (i, (name, parent)) in t.user_containers.iter().enumerate() {
            let p = parent.map_or(c_tm, |p| user_aliases.get(&p).copied().unwrap_or(0));
            let a = paje.create_container(ct_timer, p, name);
            user_aliases.insert(i, a);
        }
        for ev in &t.user_events {
            if user_aliases.get(&ev.container).copied().unwrap_or(0) == 0 {
                let a = paje.create_container(ct_timer, c_tm, &format!("User {}", ev.container));
                user_aliases.insert(ev.container, a);
            }
        }
    }
    let c_jobs = paje.create_container(ct_jobs, c_tm, "Jobs");
    let nodes = [paje.create_container(ct_node, c_tm, "Node 0")];
    let mut thread_aliases = vec![0; t.nthreads];
    for (i, alias) in thread_aliases.iter_mut().enumerate() {
        if t.trace_threads && t.tasks.get(i).is_some_and(|v| !v.is_empty()) {
            *alias = paje.create_container(ct_thread, nodes[0], &format!("Thread {i}"));
        }
    }
    let mut job_map: std::collections::BTreeMap<String, (i32, i32)> = std::collections::BTreeMap::new();
    let mut job_order = Vec::new();
    for j in &t.jobs {
        if !job_map.contains_key(&j.name) {
            let a = paje.define_entity_value(st_job, &j.name);
            let b = paje.define_entity_value(st_task, &j.name);
            job_map.insert(j.name.clone(), (a, b));
            job_order.push(j.name.clone());
        }
    }
    for j in &t.jobs {
        paje.push_state(j.start, st_job, c_jobs, job_map[&j.name].0, 0, true);
        paje.pop_state(j.stop, st_job, c_jobs);
    }
    let mut timer_ids: std::collections::BTreeSet<i64> = t.timer_events.iter().map(|e| e.timer).collect();
    for v in &t.tasks {
        for task in v {
            if task.kind == TaskKind::Timer {
                timer_ids.insert(task.id as i64);
            }
        }
    }
    let mut timer_aliases = std::collections::BTreeMap::new();
    for &id in &timer_ids {
        let a = paje.define_entity_value(st_timer, &timer_name(id));
        timer_aliases.insert(id, a);
    }
    let (mut depth, mut maxdepth) = (0usize, 0usize);
    for e in &t.timer_events {
        if e.is_start {
            depth += 1;
            maxdepth = maxdepth.max(depth);
        } else {
            depth = depth.saturating_sub(1);
        }
    }
    let levels: Vec<i32> =
        (0..maxdepth).map(|i| paje.create_container(ct_timer, c_tm, &format!("Timer level {i}"))).collect();
    depth = 0;
    for e in &t.timer_events {
        if e.is_start {
            paje.push_state(e.time, st_timer, levels[depth], timer_aliases[&e.timer], e.value, true);
            depth += 1;
        } else if depth > 0 {
            depth -= 1;
            paje.pop_state(e.time, st_timer, levels[depth]);
        }
    }
    while depth > 0 {
        depth -= 1;
        paje.pop_state(end, st_timer, levels[depth]);
    }
    if !t.user_events.is_empty() {
        let mut i_start = 0;
        for ev in &t.user_events {
            while i_start < t.user_events.len() && t.user_events[i_start].t_start < ev.t_end {
                let e = &t.user_events[i_start];
                paje.push_state_str(e.t_start, st_timer, user_aliases[&e.container], &e.data, i64::from(e.id));
                i_start += 1;
            }
            paje.pop_state(ev.t_end, st_timer, user_aliases[&ev.container]);
        }
    }
    let write_task = |paje: &mut PajeFile, task: &Task| {
        let container = thread_aliases.get(task.thread).copied().unwrap_or(0);
        match task.kind {
            TaskKind::Job => {
                let value = t.jobs.get(task.id - 1).map_or(0, |j| job_map[&j.name].1);
                if t.trace_thread_counter {
                    paje.variable(task.is_start, task.time, vt_active, c_jobs, 1.0);
                }
                if t.trace_threads {
                    if task.is_start {
                        paje.push_state(task.time, st_task, container, value, task.value, true);
                    } else {
                        paje.pop_state(task.time, st_task, container);
                    }
                }
            }
            TaskKind::Timer => {
                let value = timer_aliases[&(task.id as i64)];
                if task.is_start {
                    paje.push_state(task.time, st_timer, container, value, task.value, true);
                } else {
                    paje.pop_state(task.time, st_timer, container);
                }
            }
            TaskKind::None => {
                if task.is_start {
                    paje.push_state(task.time, st_task, container, task.id as i32, task.value, false);
                } else {
                    paje.pop_state(task.time, st_task, container);
                }
            }
        }
    };
    for v in &t.tasks {
        let mut open: Vec<&Task> = Vec::new();
        for task in v {
            if task.is_start {
                open.push(task);
            } else if open.pop().is_none() {
                continue;
            }
            write_task(&mut paje, task);
        }
        while let Some(o) = open.pop() {
            let closing = Task { time: end, is_start: false, ..*o };
            write_task(&mut paje, &closing);
        }
    }
    Some(paje.finish())
}

#[derive(Default)]
struct TreeNode {
    children: std::collections::BTreeMap<i64, TreeNode>,
    chart_size: f64,
    size: f64,
    min_size: f64,
    max_size: f64,
    name: String,
    calls: usize,
    start: u64,
}

fn print_node(n: &TreeNode, f: &mut String) {
    *f += &format!("{{ name: \"{}\"", n.name);
    *f += &format!(", calls: {}", n.calls);
    *f += &format!(", size: {}", fmt_g(n.chart_size, 4));
    *f += &format!(", value: {}", fmt_g(n.size, 4));
    *f += &format!(", min: {}", fmt_g(n.min_size, 4));
    *f += &format!(", max: {}", fmt_g(n.max_size, 4));
    if n.calls > 0 {
        *f += &format!(", avg: {}", fmt_g(n.size / n.calls as f64, 4));
    }
    if !n.children.is_empty() {
        *f += ", children: [";
        let k = n.children.len();
        for (i, c) in n.children.values().enumerate() {
            print_node(c, f);
            if i + 1 < k {
                *f += " , ";
            }
        }
        *f += "]";
    }
    *f += "}";
}

const SUNBURST_HEAD: &str = r#"
<head>
  <script src="https://cdn.jsdelivr.net/npm/d3@7"></script>
  <script src="https://unpkg.com/sunburst-chart"></script>

  <style>
    body { margin: 0 }
    .tooltip {
      white-space: pre-line !important;
      max-width: 800px !important;
      word-wrap: break-word !important;
      padding: 10px !important;
    }
  </style>
"#;

const SUNBURST_BODY: &str = r#"
</head>
<body>
  <div id="chart"></div>

  <script>
    const data =
"#;

const SUNBURST_TAIL: &str = r#"
    const color = d3.scaleOrdinal(d3.schemePaired);

    let getTime = (t) =>
    {
       if(t>=1000)  return (t/1000).toPrecision(4) + '  s';
       if(t>=0.1)   return t.toPrecision(4) + ' ms';
       if(t>=1e-4)  return (t*1e3).toPrecision(4) + ' us';

       return (t/1e6).toPrecision(4) + ' ns';
    };

    const KB_ = 1024;
    const MB_ = KB_*1024;
    const GB_ = MB_*1024;
    let getMemory = (m) =>
    {
       if(m>=GB_)  return (m/GB_).toPrecision(4) + ' GB';
       if(m>=MB_)  return (m/MB_).toPrecision(4) + ' MB';
       if(m>=KB_)  return (m/KB_).toPrecision(4) + ' KB';
       return m.toPrecision(4) + ' B';
    };

    Sunburst()
      .data(data)
      .size('size')
      .color(d => color(d.name))
      .tooltipTitle((d, node) => { return node.parent ? node.parent.data.name + " &rarr; " + d.name : d.name; })
      .tooltipContent((d, node) => {
        if(chart_type=="memory")
        {
          return `Total Memory: <i>${getMemory(d.value)}</i> <br>`
               + `Memory: <i>${getMemory(d.size)}</i>`
        }
        else
        {
          return `Time: <i>${getTime(d.value)}</i> <br>`
               + `calls: <i>${d.calls}</i> <br>`
               + `min: <i>${getTime(d.min)}</i> <br>`
               + `max: <i>${getTime(d.max)}</i> <br>`
               + `avg: <i>${getTime(d.avg)}</i>`
        }
      })
      (document.getElementById('chart'));

      // Line breaks in tooltip
      var all = document.getElementsByClassName('sunbirst-tooltip');
      for (var i = 0; i < all.length; i++) {
          all[i].white_space = "";
      }
  </script>
</body>
"#;

/// The sunburst chart of the timers and jobs (`WriteTimingChart`).
fn timing_chart(t: &Trace) -> String {
    let mut events: Vec<TimerEvent> = t.timer_events.clone();
    let mut stop_time = events.iter().map(|e| e.time).max().unwrap_or(0);
    let mut job_names: Vec<String> = Vec::new();
    for j in &t.jobs {
        let id = match job_names.iter().position(|n| *n == j.name) {
            Some(i) => i,
            None => {
                job_names.push(j.name.clone());
                job_names.len() - 1
            }
        };
        events.push(TimerEvent { time: j.start, timer: -1, thread: id, value: -1, is_start: true });
        events.push(TimerEvent { time: j.stop, timer: -1, thread: id, value: -1, is_start: false });
        stop_time = stop_time.max(j.stop);
    }
    events.sort_by_key(|e| e.time);
    let total = stop_time as f64 * 1e-6;
    let mut root =
        TreeNode { name: "all".into(), size: total, calls: 1, min_size: total, max_size: total, ..TreeNode::default() };
    // the path from the root to the open node, as child keys
    let mut path: Vec<i64> = Vec::new();
    fn node<'a>(root: &'a mut TreeNode, path: &[i64]) -> &'a mut TreeNode {
        let mut n = root;
        for k in path {
            n = n.children.get_mut(k).unwrap_or_else(|| unreachable!());
        }
        n
    }
    for e in &events {
        let is_timer = e.timer != -1;
        let id = if is_timer { e.timer } else { e.thread as i64 };
        if e.is_start {
            let cur = node(&mut root, &path);
            let need_init = !cur.children.contains_key(&id);
            let child = cur.children.entry(id).or_default();
            if need_init {
                child.name = if is_timer { timer_name(id) } else { job_names[id as usize].clone() };
                child.min_size = 1e99;
            }
            child.start = e.time;
            path.push(id);
        } else {
            if path.is_empty() {
                break;
            }
            let cur = node(&mut root, &path);
            let size = (e.time - cur.start) as f64 * 1e-6;
            cur.size += size;
            cur.chart_size += size;
            cur.min_size = cur.min_size.min(size);
            cur.max_size = cur.max_size.max(size);
            cur.calls += 1;
            path.pop();
            node(&mut root, &path).chart_size -= size;
        }
    }
    root.chart_size = 0.0;
    let mut f = String::from(SUNBURST_HEAD);
    f += SUNBURST_BODY;
    print_node(&root, &mut f);
    f += ";\n\n";
    f += "const chart_type = 'time';\n";
    f += SUNBURST_TAIL;
    f += "\n";
    f
}

/// Stops tracing and writes `<name>.trace` (unless switched off) and
/// `<name>.html` (`PajeTrace::Write`); returns the files written.
///
/// # Errors
///
/// If a file cannot be written.
pub fn write() -> io::Result<Vec<String>> {
    stop_tracing();
    let g = trace();
    let Some(t) = g.as_ref() else { return Ok(Vec::new()) };
    let mut written = Vec::new();
    if t.write_paje {
        if let Some(text) = paje_text(t) {
            let name = format!("{}.trace", t.name);
            std::fs::File::create(&name)?.write_all(&text)?;
            written.push(name);
        }
    }
    let name = format!("{}.html", t.name);
    std::fs::write(&name, timing_chart(t))?;
    written.push(name);
    Ok(written)
}
