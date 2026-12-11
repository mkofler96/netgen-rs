//! The runtime's behaviour as upstream's: range splitting, serial and
//! parallel jobs, the status stack, the profiler's report.

use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;

use netgen_core::taskmanager::{enter_task_manager, exit_task_manager, get_num_threads};
use netgen_core::*;

#[test]
fn ranges_split_like_upstream() {
    let r = IntRange::new(3, 13);
    let parts: Vec<_> = (0..3).map(|k| r.split(k, 3)).collect();
    assert_eq!(parts, vec![IntRange::new(3, 6), IntRange::new(6, 9), IntRange::new(9, 13)]);
}

#[test]
fn jobs_run_serially_without_and_in_parallel_with_a_task_manager() {
    let order = Mutex::new(Vec::new());
    parallel_job(|ti| order.lock().expect("lock").push(ti.task_nr), Some(5));
    assert_eq!(*order.lock().expect("lock"), vec![0, 1, 2, 3, 4], "in order without a task manager");
    let n = enter_task_manager(Some(4));
    assert_eq!(get_num_threads(), n);
    let sum = AtomicUsize::new(0);
    parallel_for(IntRange::new(0, 1000), |i| _ = sum.fetch_add(i, Ordering::Relaxed), None);
    assert_eq!(sum.load(Ordering::Relaxed), 499_500);
    let pieces = Mutex::new(Vec::new());
    parallel_for_range(IntRange::new(0, 10), |r| pieces.lock().expect("lock").push(r), Some(3));
    let mut p = pieces.into_inner().expect("lock");
    p.sort_by_key(|r| r.first);
    assert_eq!(p, vec![IntRange::new(0, 3), IntRange::new(3, 6), IntRange::new(6, 10)]);
    exit_task_manager();
    assert_eq!(get_num_threads(), 1);
    assert!(run_with_task_manager(get_num_threads) >= 1);
    assert_eq!(get_num_threads(), 1, "stopped again");
}

#[test]
fn status_stack() {
    reset_status();
    assert_eq!(get_status(), ("idle".into(), 100.0));
    push_status("outer");
    set_thread_percent(40.0);
    push_status("inner");
    set_thread_percent(70.0);
    assert_eq!(get_status(), ("inner".into(), 70.0));
    pop_status();
    assert_eq!(get_status(), ("outer".into(), 40.0));
    pop_status();
    assert_eq!(status::multithread().percent, 100.0);
    pop_status();
}

#[test]
fn profiler_report() {
    static T: Timer = Timer::new("my timer");
    {
        let _r = RegionTimer::new(&T);
    }
    {
        let _r = RegionTimer::new(&T);
    }
    let (calls, _) = NgProfiler::get(T.nr());
    assert_eq!(calls, 2);
    let mut out = Vec::new();
    NgProfiler::print(&mut out).expect("print");
    let text = String::from_utf8(out).expect("utf8");
    let line = text.lines().find(|l| l.ends_with(" my timer")).expect("timer line");
    assert!(line.starts_with(&format!("job {:3} calls        2, time ", T.nr())), "{line}");
}

#[test]
fn messages_respect_the_importance() {
    set_printmessage_importance(2);
    assert!(print_message(1, "shown"));
    assert!(!print_message(3, "hidden"));
}

#[test]
fn paje_trace_and_timing_chart() {
    use netgen_core::paje;
    static OUTER: Timer = Timer::new("outer timer");
    static INNER: Timer = Timer::new("inner timer");
    let dir = env!("CARGO_TARGET_TMPDIR");
    let name = format!("{dir}/ngtrace");
    paje::start_tracing(2, &name);
    {
        let _a = RegionTimer::new(&OUTER);
        let _b = RegionTimer::new(&INNER);
    }
    netgen_core::taskmanager::enter_task_manager(Some(2));
    parallel_job(|_| (), Some(4));
    netgen_core::taskmanager::exit_task_manager();
    let files = paje::write().expect("write");
    assert_eq!(files.len(), 2);
    let trace = std::fs::read_to_string(format!("{name}.trace")).expect("trace");
    assert!(trace.starts_with(paje::HEADER));
    assert!(trace.contains("\"Timer level 0\"") && trace.contains("\"Timer level 1\""), "two nested timer levels");
    assert!(trace.contains("\"outer timer\"") && trace.contains("\"inner timer\""));
    let pushes = trace.lines().filter(|l| l.starts_with("12\t")).count();
    let pops = trace.lines().filter(|l| l.starts_with("13\t")).count();
    assert_eq!(pushes, pops, "every state pushed is popped");
    assert!(pushes >= 2 + 1 + 4, "timers, the job and its tasks");
    let html = std::fs::read_to_string(format!("{name}.html")).expect("chart");
    assert!(html.contains("name: \"outer timer\"") && html.contains("children: [{ name: \"inner timer\""));
}
