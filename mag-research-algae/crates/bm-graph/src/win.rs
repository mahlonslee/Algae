// Windows equivalents of the few POSIX calls used by io.rs and mem.rs (std-only, no crates).
use std::ffi::c_void;
use std::os::windows::io::AsRawHandle;

const MEM_COMMIT_RESERVE: u32 = 0x3000;
const MEM_RELEASE: u32 = 0x8000;
const PAGE_READONLY: u32 = 0x02;
const PAGE_READWRITE: u32 = 0x04;
const FILE_MAP_READ: u32 = 0x04;

#[repr(C)]
struct ProcessMemoryCounters {
    cb: u32,
    page_fault_count: u32,
    peak_working_set: usize,
    working_set: usize,
    quota: [usize; 4],
    pagefile_usage: usize,
    peak_pagefile_usage: usize,
}

#[repr(C)]
struct MemoryStatusEx {
    length: u32,
    load: u32,
    total_phys: u64,
    rest: [u64; 6],
}

#[link(name = "kernel32")]
extern "system" {
    fn VirtualAlloc(addr: *mut c_void, len: usize, kind: u32, protect: u32) -> *mut c_void;
    fn VirtualFree(addr: *mut c_void, len: usize, kind: u32) -> i32;
    fn CreateFileMappingW(file: *mut c_void, sa: *mut c_void, protect: u32, hi: u32, lo: u32, name: *const u16) -> *mut c_void;
    fn MapViewOfFile(map: *mut c_void, access: u32, hi: u32, lo: u32, len: usize) -> *mut c_void;
    fn UnmapViewOfFile(addr: *const c_void) -> i32;
    fn CloseHandle(h: *mut c_void) -> i32;
    fn GetCurrentProcess() -> *mut c_void;
    fn TerminateProcess(p: *mut c_void, code: u32) -> i32;
    fn SetErrorMode(mode: u32) -> u32;
    fn K32GetProcessMemoryInfo(p: *mut c_void, out: *mut ProcessMemoryCounters, cb: u32) -> i32;
    fn GlobalMemoryStatusEx(out: *mut MemoryStatusEx) -> i32;
}

/// No crash or missing-disk dialogs for this process and the programs it starts.
pub fn no_crash_dialogs() {
    const FAIL_CRITICAL_ERRORS: u32 = 0x1;
    const NO_GP_FAULT_ERROR_BOX: u32 = 0x2;
    const NO_OPEN_FILE_ERROR_BOX: u32 = 0x8000;
    unsafe { SetErrorMode(FAIL_CRITICAL_ERRORS | NO_GP_FAULT_ERROR_BOX | NO_OPEN_FILE_ERROR_BOX) };
}

/// End this process now, without Windows Error Reporting and without waiting for other threads.
pub fn end_process(code: u32) -> ! {
    unsafe { TerminateProcess(GetCurrentProcess(), code) };
    std::process::exit(code as i32)
}

/// Zeroed private pages; null on failure.
pub unsafe fn map_anon(len: usize) -> *mut u8 {
    VirtualAlloc(std::ptr::null_mut(), len, MEM_COMMIT_RESERVE, PAGE_READWRITE) as *mut u8
}

/// Read-only view of a whole (non-empty) file; null on failure.
pub unsafe fn map_file_ro(file: &std::fs::File, len: usize) -> *mut u8 {
    let m = CreateFileMappingW(file.as_raw_handle() as *mut c_void, std::ptr::null_mut(), PAGE_READONLY, 0, 0, std::ptr::null());
    if m.is_null() {
        return std::ptr::null_mut();
    }
    let p = MapViewOfFile(m, FILE_MAP_READ, 0, 0, len);
    CloseHandle(m); // the view keeps the mapping alive
    p as *mut u8
}

/// Release memory from either function above (UnmapViewOfFile refuses addresses that are not file views).
pub unsafe fn unmap(p: *mut u8) {
    if UnmapViewOfFile(p as *const c_void) == 0 {
        VirtualFree(p as *mut c_void, 0, MEM_RELEASE);
    }
}

/// (working set, commit charge, peak working set, peak commit charge) in bytes.
pub fn process_memory() -> (usize, usize, usize, usize) {
    let mut c: ProcessMemoryCounters = unsafe { std::mem::zeroed() };
    c.cb = std::mem::size_of::<ProcessMemoryCounters>() as u32;
    if unsafe { K32GetProcessMemoryInfo(GetCurrentProcess(), &mut c, c.cb) } == 0 {
        return (0, 0, 0, 0);
    }
    (c.working_set, c.pagefile_usage, c.peak_working_set, c.peak_pagefile_usage)
}

pub fn total_ram_bytes() -> Option<u64> {
    let mut m: MemoryStatusEx = unsafe { std::mem::zeroed() };
    m.length = std::mem::size_of::<MemoryStatusEx>() as u32;
    if unsafe { GlobalMemoryStatusEx(&mut m) } == 0 || m.total_phys == 0 { None } else { Some(m.total_phys) }
}
