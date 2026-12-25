//! Integration tests for `bondsmith_ai::case_referee` (CASE regioisomer/diastereomer referee)
//! and `bondsmith_ai::async_stream` (non-blocking cancellable async HTTP SSE/NDJSON streaming).

use std::io::{Read, Write};
use std::net::TcpListener;
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};
use std::thread;
use std::time::{Duration, Instant};

use bondsmith_ai::async_stream::{
    AsyncStreamOutcome, MAX_HTTP_ERROR_BODY_BYTES, MAX_SSE_LINE_BYTES, MAX_TOTAL_STREAM_BYTES,
    parse_sse_data_line, post_json_stream_async, post_json_stream_cancellable,
};
use bondsmith_ai::case_referee::{
    CaseCandidate, CaseRefereeReport, CaseRefereeRequest, EvidenceKind, EvidenceSupport,
    compute_candidate_hrms_mh, referee_candidates,
};
use bondsmith_ai::{AiError, redact_secret};
use serde_json::json;

/// Writes one HTTP/1.1 chunked-transfer frame (`<hex>\r\n<payload>\r\n`).
fn write_http_chunk(stream: &mut impl Write, payload: &[u8]) {
    let header = format!("{:x}\r\n", payload.len());
    stream.write_all(header.as_bytes()).expect("chunk size");
    stream.write_all(payload).expect("chunk body");
    stream.write_all(b"\r\n").expect("chunk crlf");
    stream.flush().expect("flush chunk");
}

/// Drains HTTP request headers until `\r\n\r\n` on a mock test server socket.
fn read_http_request_head(stream: &mut impl Read) {
    let mut buf = [0u8; 2048];
    let mut acc = Vec::new();
    while !acc.windows(4).any(|w| w == b"\r\n\r\n") {
        let Ok(n) = stream.read(&mut buf) else {
            break;
        };
        if n == 0 {
            break;
        }
        acc.extend_from_slice(&buf[..n]);
        if acc.len() > 32 * 1024 {
            break;
        }
    }
}

#[test]
fn case_referee_ranks_para_vs_ortho_bromoanisole_on_1h_13c_hrms() {
    let (formula, _neutral, exact_mh) =
        compute_candidate_hrms_mh("COc1ccc(Br)cc1").expect("para-bromoanisole HRMS");
    assert_eq!(formula, "C7H7BrO");
    assert!((exact_mh - 186.975_304).abs() < 1e-4);

    // Synthetic experimental data for 4-bromoanisole (para):
    // 3 symmetry-distinct 1H signals, 5 symmetry-distinct 13C signals, and HRMS within +1.05 ppm.
    let observed_mh = exact_mh * (1.0 + 1.05e-6);

    let req = CaseRefereeRequest {
        candidates: vec![
            CaseCandidate {
                id: "ortho_bromoanisole".to_owned(),
                label: "2-Bromoanisole (ortho)".to_owned(),
                smiles: "COc1ccccc1Br".to_owned(),
                noe_distances_3d: Vec::new(),
            },
            CaseCandidate {
                id: "para_bromoanisole".to_owned(),
                label: "4-Bromoanisole (para)".to_owned(),
                smiles: "COc1ccc(Br)cc1".to_owned(),
                noe_distances_3d: Vec::new(),
            },
        ],
        observed_1h_ppm: vec![7.37, 6.79, 3.78],
        observed_13c_ppm: vec![158.9, 132.3, 115.7, 112.9, 55.4],
        observed_hsqc: Vec::new(),
        observed_hmbc: Vec::new(),
        observed_noesy: Vec::new(),
        observed_hrms_mh: Some(observed_mh),
        hrms_tol_ppm: Some(5.0),
    };

    // Serde round-trip check on request.
    let req_json = serde_json::to_string(&req).expect("serialize request");
    let req_back: CaseRefereeRequest =
        serde_json::from_str(&req_json).expect("deserialize request");
    assert_eq!(req, req_back);

    let report = referee_candidates(&req).expect("referee evaluation succeeds");

    assert_eq!(
        report.winner_id, "para_bromoanisole",
        "para-bromoanisole must rank #1 against para 1H + 13C + HRMS data; summary:\n{}",
        report.markdown_summary
    );
    assert_eq!(report.ranked_candidates.len(), 2);
    assert_eq!(report.ranked_candidates[0].rank, 1);
    assert_eq!(report.ranked_candidates[1].rank, 2);
    assert!(
        report.confidence_margin > 0.05,
        "expected positive confidence margin, got {}",
        report.confidence_margin
    );

    let winner = &report.ranked_candidates[0];
    assert_eq!(winner.formula, "C7H7BrO");
    assert_eq!(winner.hrms.within_tolerance, Some(true));
    let abs_ppm = winner.hrms.abs_error_ppm.expect("HRMS abs_error_ppm");
    assert!(abs_ppm < 2.0, "expected HRMS error < 2 ppm, got {abs_ppm}");

    // Verify explicit clickable citations across HRMS, 1H, and 13C.
    assert!(
        winner
            .citations
            .iter()
            .any(|c| c.kind == EvidenceKind::Hrms && c.support == EvidenceSupport::Supporting)
    );
    assert!(winner.citations.iter().any(|c| {
        c.kind == EvidenceKind::Proton1D
            && c.tag.starts_with("[1H: δ ")
            && c.tag.contains("-> atom a_")
            && !c.atom_ids.is_empty()
    }));
    assert!(winner.citations.iter().any(|c| {
        c.kind == EvidenceKind::Carbon1D
            && c.tag.starts_with("[13C: δ ")
            && c.tag.contains("-> atom a_")
            && !c.atom_ids.is_empty()
    }));
    assert!(report.markdown_summary.contains("4-Bromoanisole (para)"));
    assert!(report.markdown_summary.contains("C7H7BrO"));

    // Serde round-trip check on report.
    let report_json = serde_json::to_string(&report).expect("serialize report");
    let report_back: CaseRefereeReport =
        serde_json::from_str(&report_json).expect("deserialize report");
    assert_eq!(report, report_back);

    // Reverse check: ortho-bromoanisole data (5 1H signals, 7 13C signals) must pick ortho #1!
    let ortho_req = CaseRefereeRequest {
        candidates: req.candidates,
        observed_1h_ppm: vec![7.54, 7.26, 6.89, 6.84, 3.88],
        observed_13c_ppm: vec![156.0, 133.4, 128.4, 121.8, 112.1, 111.7, 56.2],
        observed_hsqc: Vec::new(),
        observed_hmbc: Vec::new(),
        observed_noesy: Vec::new(),
        observed_hrms_mh: Some(observed_mh),
        hrms_tol_ppm: Some(5.0),
    };
    let ortho_report = referee_candidates(&ortho_req).expect("ortho referee evaluation");
    assert_eq!(
        ortho_report.winner_id, "ortho_bromoanisole",
        "ortho-bromoanisole must rank #1 against ortho 1H + 13C data; summary:\n{}",
        ortho_report.markdown_summary
    );
    assert!(ortho_report.confidence_margin > 0.05);
}

#[test]
fn case_referee_scores_hsqc_ch2_editing_and_hmbc_2_3_bond_vs_gt4_contradiction() {
    // 2-ethylanisole (ortho) vs 4-ethylanisole (para) vs 2,4-dimethylanisole (no CH2!).
    // All three share exact molecular formula C9H12O.
    // Diagnostic evidence:
    // - Edited HSQC CH2 peak at (2.65, 25.0, is_ch2 = true) eliminates 2,4-dimethylanisole.
    // - HMBC from benzylic CH2 (2.65 ppm) to ipso C-OMe (157.5 ppm):
    //     * 3-bond (3J_CH) in 2-ethylanisole -> satisfied
    //     * 5-bond (>4 bonds) in 4-ethylanisole -> hard contradiction!
    let (_, _, exact_mh) =
        compute_candidate_hrms_mh("CCc1ccccc1OC").expect("2-ethylanisole HRMS");

    let req = CaseRefereeRequest {
        candidates: vec![
            CaseCandidate {
                id: "para_ethylanisole".to_owned(),
                label: "4-Ethylanisole (para)".to_owned(),
                smiles: "CCc1ccc(OC)cc1".to_owned(),
                noe_distances_3d: Vec::new(),
            },
            CaseCandidate {
                id: "dimethylanisole".to_owned(),
                label: "2,4-Dimethylanisole (no CH2)".to_owned(),
                smiles: "Cc1ccc(OC)c(C)c1".to_owned(),
                noe_distances_3d: Vec::new(),
            },
            CaseCandidate {
                id: "ortho_ethylanisole".to_owned(),
                label: "2-Ethylanisole (ortho)".to_owned(),
                smiles: "CCc1ccccc1OC".to_owned(),
                noe_distances_3d: Vec::new(),
            },
        ],
        observed_1h_ppm: Vec::new(),
        observed_13c_ppm: Vec::new(),
        observed_hsqc: vec![(2.65, 25.0, true), (3.80, 55.5, false)],
        observed_hmbc: vec![(2.65, 157.5), (3.80, 157.5)],
        observed_noesy: Vec::new(),
        observed_hrms_mh: Some(exact_mh),
        hrms_tol_ppm: Some(5.0),
    };

    let report = referee_candidates(&req).expect("2D HSQC+HMBC referee");
    assert_eq!(
        report.winner_id, "ortho_ethylanisole",
        "2-ethylanisole must win on HSQC CH2 + 3J HMBC; summary:\n{}",
        report.markdown_summary
    );

    let winner = &report.ranked_candidates[0];
    let hsqc = winner.hsqc.as_ref().expect("HSQC breakdown");
    assert_eq!(hsqc.ch2_phase_mismatches, 0);
    assert_eq!(hsqc.satisfied_count, 2);

    let hmbc = winner.hmbc.as_ref().expect("HMBC breakdown");
    assert_eq!(hmbc.satisfied_2_3_bond, 2);
    assert_eq!(hmbc.contradictions_gt_4_bond, 0);

    // Check HMBC citation format matches `[HMBC: δH ... -> δC ...]`.
    assert!(
        winner
            .citations
            .iter()
            .any(|c| c.kind == EvidenceKind::Hmbc && c.tag == "[HMBC: δH 2.65 -> δC 157.5]")
    );

    // Verify 4-ethylanisole got an HMBC >4-bond contradiction.
    let para = report
        .ranked_candidates
        .iter()
        .find(|c| c.id == "para_ethylanisole")
        .expect("para candidate");
    assert!(
        para.hmbc
            .as_ref()
            .expect("para HMBC")
            .contradictions_gt_4_bond
            >= 1,
        "para-ethylanisole benzylic CH2 -> C-OMe is 5 bonds and must contradict HMBC"
    );

    // Verify 2,4-dimethylanisole got an edited HSQC CH2 phase mismatch.
    let dme = report
        .ranked_candidates
        .iter()
        .find(|c| c.id == "dimethylanisole")
        .expect("dimethylanisole candidate");
    assert!(
        dme.hsqc
            .as_ref()
            .expect("dme HSQC")
            .ch2_phase_mismatches
            >= 1,
        "2,4-dimethylanisole has no CH2 carbon and must fail edited HSQC CH2 check"
    );
}

#[test]
fn case_referee_resolves_diastereomers_via_3d_noesy_distances() {
    // Two stereoisomers of 2-methylcyclohexanol with identical 2D connectivity:
    // SMILES atom order: 1=CH3 (~0.95 ppm), 2=CH(Me) (~1.6 ppm), 7=CH(OH) (~3.55 ppm), 8=OH.
    // cis-diastereomer has short 3D H(C1)-H(C2) contact (2.35 A < 4.5 A) and long H(C1)-Me (4.95 A).
    // trans-diastereomer has long 3D H(C1)-H(C2) distance (4.85 A >= 4.5 A) and short H(C1)-Me (2.55 A).
    let req = CaseRefereeRequest {
        candidates: vec![
            CaseCandidate {
                id: "trans_diastereomer".to_owned(),
                label: "trans-2-Methylcyclohexanol".to_owned(),
                smiles: "C[C@H]1CCCC[C@@H]1O".to_owned(),
                noe_distances_3d: vec![(2, 7, 4.85), (1, 7, 2.55)],
            },
            CaseCandidate {
                id: "cis_diastereomer".to_owned(),
                label: "cis-2-Methylcyclohexanol".to_owned(),
                smiles: "C[C@H]1CCCC[C@H]1O".to_owned(),
                noe_distances_3d: vec![(2, 7, 2.35), (1, 7, 4.95)],
            },
        ],
        observed_1h_ppm: Vec::new(),
        observed_13c_ppm: Vec::new(),
        observed_hsqc: Vec::new(),
        observed_hmbc: Vec::new(),
        observed_noesy: vec![
            (3.55, 1.55, "strong".to_owned()),
            (3.55, 0.95, "absent".to_owned()),
        ],
        observed_hrms_mh: None,
        hrms_tol_ppm: None,
    };

    let report = referee_candidates(&req).expect("diastereomer NOESY referee");
    assert_eq!(
        report.winner_id, "cis_diastereomer",
        "cis diastereomer must win on 3D NOESY constraints; summary:\n{}",
        report.markdown_summary
    );
    assert!(report.confidence_margin > 0.30);

    let winner = &report.ranked_candidates[0];
    let noesy = winner.noesy.as_ref().expect("NOESY breakdown");
    assert_eq!(noesy.satisfied_lt_4_5a, 2);
    assert_eq!(noesy.contradictions_long_range, 0);
    assert_eq!(noesy.used_3d_distance_count, 2);

    let loser = &report.ranked_candidates[1];
    let loser_noesy = loser.noesy.as_ref().expect("loser NOESY breakdown");
    assert_eq!(loser_noesy.contradictions_long_range, 2);
}

#[test]
fn async_stream_cancels_indefinite_ttfb_stall_within_400ms() {
    let listener = TcpListener::bind("127.0.0.1:0").expect("bind loopback stall listener");
    let addr = listener.local_addr().expect("listener addr");
    let accepted = Arc::new(AtomicBool::new(false));
    let server_accepted = Arc::clone(&accepted);
    let stop_server = Arc::new(AtomicBool::new(false));
    let server_stop_flag = Arc::clone(&stop_server);

    // Mock HTTP server that accepts TCP and stalls indefinitely without sending a single byte.
    let server_thread = thread::spawn(move || {
        if let Ok((stream, _)) = listener.accept() {
            server_accepted.store(true, Ordering::Release);
            while !server_stop_flag.load(Ordering::Acquire) {
                thread::sleep(Duration::from_millis(10));
            }
            drop(stream);
        }
    });

    let cancel = Arc::new(AtomicBool::new(false));
    let cancel_trigger = Arc::clone(&cancel);
    let wait_accepted = Arc::clone(&accepted);
    let cancel_thread = thread::spawn(move || {
        let wait_deadline = Instant::now() + Duration::from_secs(2);
        while !wait_accepted.load(Ordering::Acquire) && Instant::now() < wait_deadline {
            thread::sleep(Duration::from_millis(5));
        }
        thread::sleep(Duration::from_millis(60));
        cancel_trigger.store(true, Ordering::SeqCst);
    });

    let url = format!("http://{addr}/v1/chat/completions");
    let headers = vec![("Authorization".to_owned(), "Bearer sk-test-ttfb-123456".to_owned())];
    let body = json!({ "model": "demo", "stream": true });

    let started = Instant::now();
    let result = post_json_stream_cancellable(
        &url,
        &headers,
        &body,
        Duration::from_secs(120),
        Arc::clone(&cancel),
        |_line| Ok(()),
    );
    let elapsed = started.elapsed();

    stop_server.store(true, Ordering::Release);
    let _ = std::net::TcpStream::connect(addr);
    let _ = cancel_thread.join();
    let _ = server_thread.join();

    assert!(
        matches!(result, Err(AiError::Cancelled)),
        "expected Err(AiError::Cancelled) on TTFB stall, got {result:?}"
    );
    assert!(
        elapsed >= Duration::from_millis(50),
        "cancellation fired suspiciously early ({elapsed:?})"
    );
    assert!(
        elapsed < Duration::from_millis(1500),
        "TTFB stall cancellation took {elapsed:?} (must be < 1500 ms)"
    );
}

#[test]
fn async_stream_cancels_mid_chunk_stall_after_delivering_first_line() {
    let listener = TcpListener::bind("127.0.0.1:0").expect("bind loopback mid-stall listener");
    let addr = listener.local_addr().expect("listener addr");
    let stop_server = Arc::new(AtomicBool::new(false));
    let server_stop_flag = Arc::clone(&stop_server);

    let server_thread = thread::spawn(move || {
        if let Ok((mut stream, _)) = listener.accept() {
            if server_stop_flag.load(Ordering::Acquire) {
                return;
            }
            read_http_request_head(&mut stream);
            let head = "HTTP/1.1 200 OK\r\nContent-Type: text/event-stream\r\nTransfer-Encoding: chunked\r\n\r\n";
            stream.write_all(head.as_bytes()).expect("write head");
            write_http_chunk(&mut stream, b"data: {\"step\":1}\n");
            // Stall indefinitely before sending chunk 2 or closing chunked transfer.
            while !server_stop_flag.load(Ordering::Acquire) {
                thread::sleep(Duration::from_millis(10));
            }
            drop(stream);
        }
    });

    let cancel = Arc::new(AtomicBool::new(false));
    let cancel_from_cb = Arc::clone(&cancel);
    let cancel_started = Arc::new(std::sync::OnceLock::<Instant>::new());
    let cancel_started_cb = Arc::clone(&cancel_started);
    let mut received: Vec<String> = Vec::new();

    let url = format!("http://{addr}/stream");
    let result = post_json_stream_cancellable(
        &url,
        &[],
        &json!({ "stream": true }),
        Duration::from_secs(120),
        Arc::clone(&cancel),
        |line| {
            received.push(line.to_owned());
            if received.len() == 1 {
                let trigger = Arc::clone(&cancel_from_cb);
                let started_slot = Arc::clone(&cancel_started_cb);
                thread::spawn(move || {
                    thread::sleep(Duration::from_millis(30));
                    let _ = started_slot.set(Instant::now());
                    trigger.store(true, Ordering::SeqCst);
                });
            }
            Ok(())
        },
    );
    let elapsed = cancel_started
        .get()
        .expect("mid-chunk cancel trigger should have fired")
        .elapsed();

    stop_server.store(true, Ordering::Release);
    let _ = std::net::TcpStream::connect(addr);
    let _ = server_thread.join();

    assert_eq!(received, vec!["data: {\"step\":1}".to_owned()]);
    assert!(matches!(result, Err(AiError::Cancelled)));
    assert!(
        elapsed < Duration::from_millis(400),
        "mid-chunk stall cancellation took {elapsed:?} after trigger (must be < 400 ms)"
    );
}

#[test]
fn async_stream_delivers_chunked_sse_lines_cleanly_in_order() {
    let listener = TcpListener::bind("127.0.0.1:0").expect("bind loopback SSE server");
    let addr = listener.local_addr().expect("listener addr");

    let server_thread = thread::spawn(move || {
        let (mut stream, _) = listener.accept().expect("accept SSE client");
        read_http_request_head(&mut stream);
        let head = "HTTP/1.1 200 OK\r\nContent-Type: text/event-stream\r\nTransfer-Encoding: chunked\r\nConnection: close\r\n\r\n";
        stream.write_all(head.as_bytes()).expect("write SSE head");
        stream.flush().expect("flush head");

        // Deliberately split lines across chunk boundaries, including CRLF split across chunks.
        write_http_chunk(&mut stream, b"data: {\"seq\":1,\"text\":\"hello\"}\n\n");
        thread::sleep(Duration::from_millis(10));
        write_http_chunk(&mut stream, b"data: {\"seq\":2,");
        write_http_chunk(&mut stream, b"\"text\":\"world\"}\r");
        write_http_chunk(&mut stream, b"\n\ndata: [DONE]\n");
        // Final 0-byte chunk closes HTTP/1.1 chunked encoding.
        stream.write_all(b"0\r\n\r\n").expect("chunk eof");
        stream.flush().expect("flush eof");
    });

    let cancel = Arc::new(AtomicBool::new(false));
    let url = format!("http://{addr}/sse");
    let mut lines: Vec<String> = Vec::new();

    let outcome: AsyncStreamOutcome = post_json_stream_cancellable(
        &url,
        &[("Accept".to_owned(), "text/event-stream".to_owned())],
        &json!({ "prompt": "rank isomers" }),
        Duration::from_secs(10),
        cancel,
        |line| {
            lines.push(line.to_owned());
            Ok(())
        },
    )
    .expect("SSE stream must complete cleanly");

    let _ = server_thread.join();

    let expected_lines = vec![
        "data: {\"seq\":1,\"text\":\"hello\"}".to_owned(),
        String::new(),
        "data: {\"seq\":2,\"text\":\"world\"}".to_owned(),
        String::new(),
        "data: [DONE]".to_owned(),
    ];
    assert_eq!(lines, expected_lines);

    let data_payloads: Vec<&str> = lines
        .iter()
        .filter_map(|l| parse_sse_data_line(l))
        .collect();
    assert_eq!(
        data_payloads,
        vec![
            "{\"seq\":1,\"text\":\"hello\"}",
            "{\"seq\":2,\"text\":\"world\"}",
            "[DONE]",
        ]
    );

    assert_eq!(outcome.status_code, 200);
    assert_eq!(outcome.lines_delivered, expected_lines.len());
    assert!(outcome.bytes_received > 0);
    assert!(outcome.completed_eof);

    // Verify AsyncStreamOutcome derives Serialize + Deserialize cleanly.
    let encoded = serde_json::to_string(&outcome).expect("serialize outcome");
    let decoded: AsyncStreamOutcome = serde_json::from_str(&encoded).expect("deserialize outcome");
    assert_eq!(outcome, decoded);
}

#[test]
fn async_stream_enforces_line_limit_and_redacts_bounded_error_body() {
    // 1. Bounded 16 KiB error body + secret redaction via `redact_secret`.
    let secret = "sk-ant-api03-supersecretvalue987654";
    let listener = TcpListener::bind("127.0.0.1:0").expect("bind loopback 401 server");
    let addr = listener.local_addr().expect("401 addr");

    let server_thread = thread::spawn(move || {
        let (mut stream, _) = listener.accept().expect("accept 401 client");
        read_http_request_head(&mut stream);
        let mut body = format!("Unauthorized request echoed token {secret} ");
        body.push_str(&"X".repeat(MAX_HTTP_ERROR_BODY_BYTES + 8 * 1024));
        let resp = format!(
            "HTTP/1.1 401 Unauthorized\r\nContent-Type: text/plain\r\nContent-Length: {}\r\nConnection: close\r\n\r\n{}",
            body.len(),
            body
        );
        let _ = stream.write_all(resp.as_bytes());
        let _ = stream.flush();
    });

    let err = post_json_stream_cancellable(
        &format!("http://{addr}/v1/messages"),
        &[("Authorization".to_owned(), format!("Bearer {secret}"))],
        &json!({ "stream": true }),
        Duration::from_secs(10),
        Arc::new(AtomicBool::new(false)),
        |_| Ok(()),
    )
    .expect_err("HTTP 401 must return error");
    let _ = server_thread.join();

    let msg = err.to_string();
    assert!(
        !msg.contains(secret),
        "raw secret leaked in HTTP error message!"
    );
    assert!(
        msg.contains(&redact_secret(secret)),
        "expected redacted secret `{}` in error message, got: {}",
        redact_secret(secret),
        &msg[..msg.len().min(300)]
    );
    assert!(
        msg.contains("[truncated]"),
        "expected oversized >16 KiB error body to be truncated"
    );
    assert!(
        msg.len() <= MAX_HTTP_ERROR_BODY_BYTES + 512,
        "error message exceeded bounded 16 KiB budget (len = {})",
        msg.len()
    );

    // 2. Bounded MAX_SSE_LINE_BYTES (2 MiB) enforcement.
    let listener2 = TcpListener::bind("127.0.0.1:0").expect("bind oversized line server");
    let addr2 = listener2.local_addr().expect("oversized addr");

    let server_thread2 = thread::spawn(move || {
        if let Ok((mut stream, _)) = listener2.accept() {
            read_http_request_head(&mut stream);
            let head = "HTTP/1.1 200 OK\r\nContent-Type: text/event-stream\r\nTransfer-Encoding: chunked\r\n\r\n";
            if stream.write_all(head.as_bytes()).is_ok() {
                let block = vec![b'A'; 64 * 1024];
                let chunks = (MAX_SSE_LINE_BYTES / block.len()) + 2;
                for _ in 0..chunks {
                    let frame_hdr = format!("{:x}\r\n", block.len());
                    if stream.write_all(frame_hdr.as_bytes()).is_err()
                        || stream.write_all(&block).is_err()
                        || stream.write_all(b"\r\n").is_err()
                    {
                        break;
                    }
                }
            }
        }
    });

    let err2 = post_json_stream_cancellable(
        &format!("http://{addr2}/oversized"),
        &[],
        &json!({ "stream": true }),
        Duration::from_secs(10),
        Arc::new(AtomicBool::new(false)),
        |_| Ok(()),
    )
    .expect_err("oversized SSE line (>2 MiB) must error");
    let _ = server_thread2.join();

    let msg2 = err2.to_string();
    assert!(
        msg2.contains("exceeded maximum size"),
        "expected line-limit error message, got: {msg2}"
    );
}

#[test]
fn async_stream_enforces_ssrf_loopback_policy_and_blocks_redirects() {
    let disallowed_urls = [
        "http://api.openai.com/v1/chat/completions",
        "http://localhost.evil.com/v1/chat/completions",
        "http://127.0.0.1.evil.com/v1/chat/completions",
        "http://10.0.0.1:8080/v1/chat/completions",
        "http://169.254.169.254/latest/meta-data",
        "https://169.254.169.254/latest/meta-data",
        "https://[fe80::1]/v1/messages",
        "https://0.0.0.0/v1/messages",
        "https://[::]/v1/messages",
        "https://[::ffff:169.254.169.254]/latest/meta-data",
        "https://user:secret@api.openai.com/v1/chat/completions",
        "http://user:secret@127.0.0.1:8080/v1/chat/completions",
        "file:///etc/passwd",
        "ftp://127.0.0.1/stream",
    ];

    for bad_url in disallowed_urls {
        let err = post_json_stream_cancellable(
            bad_url,
            &[],
            &json!({ "stream": true }),
            Duration::from_secs(2),
            Arc::new(AtomicBool::new(false)),
            |_| Ok(()),
        )
        .expect_err(&format!("URL must be rejected by SSRF/loopback policy: {bad_url}"));
        assert!(
            matches!(err, AiError::Config(_)),
            "expected AiError::Config for `{bad_url}`, got {err:?}"
        );
    }

    // Verify HTTP redirects are never followed (`Policy::none()`) and target receives 0 hits.
    let target_listener = TcpListener::bind("127.0.0.1:0").expect("bind redirect target");
    target_listener
        .set_nonblocking(true)
        .expect("nonblocking target");
    let target_addr = target_listener.local_addr().expect("target addr");

    let redirect_listener = TcpListener::bind("127.0.0.1:0").expect("bind redirector");
    let redirect_addr = redirect_listener.local_addr().expect("redirect addr");
    let redirect_thread = thread::spawn(move || {
        if let Ok((mut stream, _)) = redirect_listener.accept() {
            read_http_request_head(&mut stream);
            let resp = format!(
                "HTTP/1.1 302 Found\r\nLocation: http://{target_addr}/stolen\r\nContent-Length: 0\r\nConnection: close\r\n\r\n"
            );
            let _ = stream.write_all(resp.as_bytes());
            let _ = stream.flush();
        }
    });

    let err = post_json_stream_cancellable(
        &format!("http://{redirect_addr}/v1/messages"),
        &[("Authorization".to_owned(), "Bearer sk-do-not-redirect-9999".to_owned())],
        &json!({ "stream": true }),
        Duration::from_secs(5),
        Arc::new(AtomicBool::new(false)),
        |_| Ok(()),
    )
    .expect_err("HTTP 302 redirect must not be followed");
    let _ = redirect_thread.join();

    assert!(
        err.to_string().contains("302"),
        "expected HTTP 302 error, got: {err}"
    );
    assert!(
        target_listener.accept().is_err(),
        "redirect target must never receive a connection"
    );

    // Verify query-parameter API key secrets are redacted in error bodies.
    let query_secret = "AIzaSySuperSecretKeyValue778899";
    let err_listener = TcpListener::bind("127.0.0.1:0").expect("bind 403 server");
    let err_addr = err_listener.local_addr().expect("403 addr");
    let err_thread = thread::spawn(move || {
        if let Ok((mut stream, _)) = err_listener.accept() {
            read_http_request_head(&mut stream);
            let body = format!("Forbidden for key {query_secret}");
            let resp = format!(
                "HTTP/1.1 403 Forbidden\r\nContent-Type: text/plain\r\nContent-Length: {}\r\nConnection: close\r\n\r\n{}",
                body.len(),
                body
            );
            let _ = stream.write_all(resp.as_bytes());
            let _ = stream.flush();
        }
    });

    let err3 = post_json_stream_cancellable(
        &format!("http://{err_addr}/v1/models:stream?key={query_secret}"),
        &[],
        &json!({ "stream": true }),
        Duration::from_secs(5),
        Arc::new(AtomicBool::new(false)),
        |_| Ok(()),
    )
    .expect_err("HTTP 403 must return error");
    let _ = err_thread.join();

    let msg3 = err3.to_string();
    assert!(!msg3.contains(query_secret), "query secret leaked: {msg3}");
    assert!(msg3.contains(&redact_secret(query_secret)));
}

#[test]
fn async_stream_async_and_nested_runtime_cancel_promptly_on_ttfb_stall() {
    let rt = tokio::runtime::Builder::new_current_thread()
        .enable_all()
        .build()
        .expect("build test Tokio runtime");

    // 1. Direct `post_json_stream_async` cancellation latency from cancel-flip to return.
    let listener1 = TcpListener::bind("127.0.0.1:0").expect("bind async TTFB stall listener");
    let addr1 = listener1.local_addr().expect("addr1");
    let accepted1 = Arc::new(AtomicBool::new(false));
    let accepted1_srv = Arc::clone(&accepted1);
    let stop1 = Arc::new(AtomicBool::new(false));
    let stop1_srv = Arc::clone(&stop1);
    let srv1 = thread::spawn(move || {
        if let Ok((stream, _)) = listener1.accept() {
            accepted1_srv.store(true, Ordering::Release);
            while !stop1_srv.load(Ordering::Acquire) {
                thread::sleep(Duration::from_millis(5));
            }
            drop(stream);
        }
    });

    let cancel1 = Arc::new(AtomicBool::new(false));
    let cancel1_trig = Arc::clone(&cancel1);
    let accepted1_wait = Arc::clone(&accepted1);
    let stop1_wait = Arc::clone(&stop1);
    let trigger_time1 = Arc::new(std::sync::OnceLock::<Instant>::new());
    let trigger_time1_set = Arc::clone(&trigger_time1);
    let trig1 = thread::spawn(move || {
        let wait_deadline = Instant::now() + Duration::from_secs(5);
        while !accepted1_wait.load(Ordering::Acquire)
            && !stop1_wait.load(Ordering::Acquire)
            && Instant::now() < wait_deadline
        {
            thread::sleep(Duration::from_millis(5));
        }
        if stop1_wait.load(Ordering::Acquire) {
            return;
        }
        thread::sleep(Duration::from_millis(40));
        let _ = trigger_time1_set.set(Instant::now());
        cancel1_trig.store(true, Ordering::SeqCst);
    });

    let res1 = rt.block_on(post_json_stream_async(
        &format!("http://{addr1}/async-stall"),
        &[],
        &json!({ "stream": true }),
        Duration::from_secs(60),
        Arc::clone(&cancel1),
        |_| Ok(()),
    ));
    let cancel_latency1 = trigger_time1
        .get()
        .expect("cancel1 triggered")
        .elapsed();
    stop1.store(true, Ordering::Release);
    // Unblock `listener1.accept()` if cancellation or an error raced ahead of TCP connect.
    let _ = std::net::TcpStream::connect(addr1);
    let _ = trig1.join();
    let _ = srv1.join();

    assert!(matches!(res1, Err(AiError::Cancelled)));
    assert!(
        cancel_latency1 < Duration::from_millis(250),
        "post_json_stream_async cancel latency was {cancel_latency1:?} (must be < 250 ms)"
    );

    // 2. Sync `post_json_stream_cancellable` called INSIDE an active Tokio runtime.
    let listener2 = TcpListener::bind("127.0.0.1:0").expect("bind nested TTFB stall listener");
    let addr2 = listener2.local_addr().expect("addr2");
    let accepted2 = Arc::new(AtomicBool::new(false));
    let accepted2_srv = Arc::clone(&accepted2);
    let stop2 = Arc::new(AtomicBool::new(false));
    let stop2_srv = Arc::clone(&stop2);
    let srv2 = thread::spawn(move || {
        if let Ok((stream, _)) = listener2.accept() {
            accepted2_srv.store(true, Ordering::Release);
            while !stop2_srv.load(Ordering::Acquire) {
                thread::sleep(Duration::from_millis(5));
            }
            drop(stream);
        }
    });

    let cancel2 = Arc::new(AtomicBool::new(false));
    let cancel2_trig = Arc::clone(&cancel2);
    let accepted2_wait = Arc::clone(&accepted2);
    let stop2_wait = Arc::clone(&stop2);
    let trigger_time2 = Arc::new(std::sync::OnceLock::<Instant>::new());
    let trigger_time2_set = Arc::clone(&trigger_time2);
    let trig2 = thread::spawn(move || {
        let wait_deadline = Instant::now() + Duration::from_secs(5);
        while !accepted2_wait.load(Ordering::Acquire)
            && !stop2_wait.load(Ordering::Acquire)
            && Instant::now() < wait_deadline
        {
            thread::sleep(Duration::from_millis(5));
        }
        if stop2_wait.load(Ordering::Acquire) {
            return;
        }
        thread::sleep(Duration::from_millis(40));
        let _ = trigger_time2_set.set(Instant::now());
        cancel2_trig.store(true, Ordering::SeqCst);
    });

    let res2 = rt.block_on(async {
        post_json_stream_cancellable(
            &format!("http://{addr2}/nested-stall"),
            &[],
            &json!({ "stream": true }),
            Duration::from_secs(60),
            Arc::clone(&cancel2),
            |_| Ok(()),
        )
    });
    let cancel_latency2 = trigger_time2
        .get()
        .expect("cancel2 triggered")
        .elapsed();
    stop2.store(true, Ordering::Release);
    // Unblock `listener2.accept()` if cancellation or an error raced ahead of TCP connect.
    let _ = std::net::TcpStream::connect(addr2);
    let _ = trig2.join();
    let _ = srv2.join();

    assert!(matches!(res2, Err(AiError::Cancelled)));
    assert!(
        cancel_latency2 < Duration::from_millis(250),
        "nested-runtime cancel latency was {cancel_latency2:?} (must be < 250 ms)"
    );
}

#[test]
fn case_referee_validates_inputs_and_handles_zero_proton_candidates_with_finite_json() {
    // Reject empty candidates.
    let empty_err = referee_candidates(&CaseRefereeRequest {
        candidates: Vec::new(),
        observed_1h_ppm: vec![7.26],
        observed_13c_ppm: Vec::new(),
        observed_hsqc: Vec::new(),
        observed_hmbc: Vec::new(),
        observed_noesy: Vec::new(),
        observed_hrms_mh: None,
        hrms_tol_ppm: None,
    })
    .expect_err("empty candidate list must error");
    assert!(matches!(empty_err, AiError::InvalidArgs { .. }));

    // Reject NaN or non-positive HRMS tolerance.
    for bad_tol in [f64::NAN, f64::INFINITY, 0.0, -2.5] {
        let err = referee_candidates(&CaseRefereeRequest {
            candidates: vec![CaseCandidate {
                id: "chcl3".to_owned(),
                label: "Chloroform".to_owned(),
                smiles: "ClC(Cl)Cl".to_owned(),
                noe_distances_3d: Vec::new(),
            }],
            observed_1h_ppm: vec![7.26],
            observed_13c_ppm: Vec::new(),
            observed_hsqc: Vec::new(),
            observed_hmbc: Vec::new(),
            observed_noesy: Vec::new(),
            observed_hrms_mh: Some(118.922),
            hrms_tol_ppm: Some(bad_tol),
        })
        .expect_err("non-finite or non-positive hrms_tol_ppm must error");
        assert!(matches!(err, AiError::InvalidArgs { .. }));
    }

    // Compare CHCl3 (1 proton) vs CCl4 (0 protons, wrong HRMS formula) across all modalities.
    let (_, _, chcl3_mh) = compute_candidate_hrms_mh("ClC(Cl)Cl").expect("CHCl3 HRMS");
    let report = referee_candidates(&CaseRefereeRequest {
        candidates: vec![
            CaseCandidate {
                id: "ccl4".to_owned(),
                label: "Carbon tetrachloride".to_owned(),
                smiles: "ClC(Cl)(Cl)Cl".to_owned(),
                noe_distances_3d: Vec::new(),
            },
            CaseCandidate {
                id: "chcl3".to_owned(),
                label: "Chloroform".to_owned(),
                smiles: "ClC(Cl)Cl".to_owned(),
                noe_distances_3d: Vec::new(),
            },
        ],
        observed_1h_ppm: vec![7.26],
        observed_13c_ppm: vec![77.2],
        observed_hsqc: vec![(7.26, 77.2, false)],
        observed_hmbc: vec![(7.26, 77.2)],
        observed_noesy: vec![(7.26, 7.26, "weak".to_owned())],
        observed_hrms_mh: Some(chcl3_mh),
        hrms_tol_ppm: Some(5.0),
    })
    .expect("referee evaluation with zero-proton candidate must succeed");

    assert_eq!(report.winner_id, "chcl3");
    let loser = &report.ranked_candidates[1];
    assert_eq!(loser.id, "ccl4");
    assert_eq!(loser.hrms.within_tolerance, Some(false));
    assert!(loser.contradiction_count >= 4);

    // Must serialize cleanly without NaN/Infinity becoming JSON null.
    let encoded = serde_json::to_string(&report).expect("serialize report");
    let decoded: CaseRefereeReport = serde_json::from_str(&encoded).expect("roundtrip report");
    assert_eq!(report, decoded);
}

#[test]
fn case_referee_hsqc_bipartite_matching_blocks_para_from_satisfying_four_aryl_peaks_and_allows_ch2_pair()
{
    // Regression for AR-V05-2 P1-9:
    // 1) Symmetric para-bromoanisole (only 2 unique aryl CH groups + 1 OCH3) CANNOT satisfy
    //    4 distinct aryl CH HSQC peaks from a meta/ortho isomer without contradictions.
    let four_aryl_plus_ome = vec![
        (7.52, 132.5, false),
        (7.14, 130.0, false),
        (7.04, 123.5, false),
        (6.85, 114.0, false),
        (3.80, 55.5, false),
    ];

    let req = CaseRefereeRequest {
        candidates: vec![
            CaseCandidate {
                id: "para_bromoanisole".to_owned(),
                label: "4-Bromoanisole (para)".to_owned(),
                smiles: "COc1ccc(Br)cc1".to_owned(),
                noe_distances_3d: Vec::new(),
            },
            CaseCandidate {
                id: "meta_bromoanisole".to_owned(),
                label: "3-Bromoanisole (meta)".to_owned(),
                smiles: "COc1cccc(Br)c1".to_owned(),
                noe_distances_3d: Vec::new(),
            },
        ],
        observed_1h_ppm: Vec::new(),
        observed_13c_ppm: Vec::new(),
        observed_hsqc: four_aryl_plus_ome,
        observed_hmbc: Vec::new(),
        observed_noesy: Vec::new(),
        observed_hrms_mh: None,
        hrms_tol_ppm: None,
    };

    let report = referee_candidates(&req).expect("HSQC bipartite referee succeeds");
    assert_eq!(
        report.winner_id, "meta_bromoanisole",
        "meta-bromoanisole (4 unique aryl CH groups) must beat symmetric para (2 unique aryl CH groups); summary:\n{}",
        report.markdown_summary
    );

    let meta = report
        .ranked_candidates
        .iter()
        .find(|c| c.id == "meta_bromoanisole")
        .expect("meta candidate");
    let para = report
        .ranked_candidates
        .iter()
        .find(|c| c.id == "para_bromoanisole")
        .expect("para candidate");

    let meta_hsqc = meta.hsqc.as_ref().expect("meta HSQC");
    let para_hsqc = para.hsqc.as_ref().expect("para HSQC");
    assert_eq!(
        meta_hsqc.contradictions, 0,
        "meta has 4 unique aryl CH + 1 OCH3 sites and must have 0 HSQC contradictions"
    );
    assert!(
        para_hsqc.contradictions >= 2,
        "para has only 2 unique aryl CH groups and must incur >=2 contradictions on 4 distinct aryl CH peaks; got {para_hsqc:?}"
    );
    assert!(
        para_hsqc.satisfied_count <= 3,
        "para has only 3 unique protonated carbon groups total; got satisfied={}",
        para_hsqc.satisfied_count
    );
    assert!(
        para.citations
            .iter()
            .filter(|c| c.kind == EvidenceKind::Hsqc && c.tag.contains("unmatched excess"))
            .count()
            >= 2,
        "expected >=2 unmatched excess HSQC citations for para: {:?}",
        para.citations
    );

    // Also test pure 4 aryl CH peaks (without OCH3): para STILL cannot satisfy all 4 aryl CH peaks.
    let aryl_only_req = CaseRefereeRequest {
        candidates: vec![
            CaseCandidate {
                id: "para".to_owned(),
                label: "4-Bromoanisole".to_owned(),
                smiles: "COc1ccc(Br)cc1".to_owned(),
                noe_distances_3d: Vec::new(),
            },
            CaseCandidate {
                id: "ortho".to_owned(),
                label: "2-Bromoanisole".to_owned(),
                smiles: "COc1ccccc1Br".to_owned(),
                noe_distances_3d: Vec::new(),
            },
        ],
        observed_1h_ppm: Vec::new(),
        observed_13c_ppm: Vec::new(),
        observed_hsqc: vec![
            (7.52, 133.0, false),
            (7.24, 128.5, false),
            (6.90, 121.5, false),
            (6.85, 112.0, false),
        ],
        observed_hmbc: Vec::new(),
        observed_noesy: Vec::new(),
        observed_hrms_mh: None,
        hrms_tol_ppm: None,
    };
    let aryl_only_report = referee_candidates(&aryl_only_req).expect("aryl-only HSQC referee");
    assert_eq!(aryl_only_report.winner_id, "ortho");
    let para_only = aryl_only_report
        .ranked_candidates
        .iter()
        .find(|c| c.id == "para")
        .unwrap();
    let para_only_hsqc = para_only.hsqc.as_ref().unwrap();
    assert!(
        para_only_hsqc.contradictions >= 2,
        "para must have >=2 contradictions on 4 aryl CH peaks even when OCH3 slot is free: {para_only_hsqc:?}"
    );
    assert!(para_only_hsqc.satisfied_count <= 2);

    // 2) Capacity-2 CH2 matching allows two diastereotopic CH2 HSQC peaks without contradiction,
    //    while a 3rd peak on the same CH2 group exceeds capacity and produces a contradiction.
    let ch2_pair_req = CaseRefereeRequest {
        candidates: vec![CaseCandidate {
            id: "ethanol".to_owned(),
            label: "Ethanol".to_owned(),
            smiles: "CCO".to_owned(),
            noe_distances_3d: Vec::new(),
        }],
        observed_1h_ppm: Vec::new(),
        observed_13c_ppm: Vec::new(),
        observed_hsqc: vec![
            (3.75, 58.0, true),
            (3.55, 58.0, true),
            (1.20, 18.0, false),
        ],
        observed_hmbc: Vec::new(),
        observed_noesy: Vec::new(),
        observed_hrms_mh: None,
        hrms_tol_ppm: None,
    };
    let ch2_pair_rep = referee_candidates(&ch2_pair_req).expect("CH2 pair referee");
    let eth_hsqc = ch2_pair_rep.ranked_candidates[0].hsqc.as_ref().unwrap();
    assert_eq!(eth_hsqc.contradictions, 0, "two diastereotopic CH2 peaks must both match: {eth_hsqc:?}");
    assert_eq!(eth_hsqc.satisfied_count, 3);

    let mut ch2_triple_req = ch2_pair_req;
    ch2_triple_req.observed_hsqc.push((3.95, 58.0, true));
    let ch2_triple_rep = referee_candidates(&ch2_triple_req).expect("CH2 triple referee");
    let eth_triple_hsqc = ch2_triple_rep.ranked_candidates[0].hsqc.as_ref().unwrap();
    assert!(
        eth_triple_hsqc.contradictions >= 1,
        "3rd CH2 HSQC peak on a single CH2 site must trigger a contradiction: {eth_triple_hsqc:?}"
    );
}

#[test]
fn async_stream_enforces_cumulative_32_mib_total_response_cap() {
    // Regression for AR-V05-1 P2-10: streaming many short lines (each << MAX_SSE_LINE_BYTES)
    // must still abort once cumulative bytes exceed MAX_TOTAL_STREAM_BYTES (32 MiB).
    assert_eq!(MAX_TOTAL_STREAM_BYTES, 32 * 1024 * 1024);

    let listener = TcpListener::bind("127.0.0.1:0").expect("bind runaway stream listener");
    let addr = listener.local_addr().expect("runaway addr");

    let server_thread = thread::spawn(move || {
        if let Ok((mut stream, _)) = listener.accept() {
            read_http_request_head(&mut stream);
            let head = "HTTP/1.1 200 OK\r\nContent-Type: text/event-stream\r\nTransfer-Encoding: chunked\r\n\r\n";
            if stream.write_all(head.as_bytes()).is_ok() {
                // Build a 64 KiB chunk of valid 1 KiB SSE lines (each well under MAX_SSE_LINE_BYTES).
                let mut line = b"data: ".to_vec();
                line.resize(1023, b'x');
                line.push(b'\n');
                let mut chunk = Vec::with_capacity(64 * 1024);
                for _ in 0..64 {
                    chunk.extend_from_slice(&line);
                }
                let frame_hdr = format!("{:x}\r\n", chunk.len());
                // Attempt to send 34 MiB (> 32 MiB cap).
                let total_chunks = (MAX_TOTAL_STREAM_BYTES / chunk.len()) + 32;
                for _ in 0..total_chunks {
                    if stream.write_all(frame_hdr.as_bytes()).is_err()
                        || stream.write_all(&chunk).is_err()
                        || stream.write_all(b"\r\n").is_err()
                    {
                        break;
                    }
                }
            }
        }
    });

    let mut line_count = 0usize;
    let err = post_json_stream_cancellable(
        &format!("http://{addr}/runaway"),
        &[],
        &json!({ "stream": true }),
        Duration::from_secs(15),
        Arc::new(AtomicBool::new(false)),
        |_line| {
            line_count += 1;
            Ok(())
        },
    )
    .expect_err("stream exceeding MAX_TOTAL_STREAM_BYTES must error");
    let _ = server_thread.join();

    let msg = err.to_string();
    assert!(
        matches!(err, AiError::Http(_)) && msg.contains("maximum total response size"),
        "expected cumulative byte-cap Http error, got: {err:?}"
    );
    assert!(
        line_count > 0 && line_count <= (MAX_TOTAL_STREAM_BYTES / 1024) + 64,
        "stream should abort promptly at the 32 MiB cap, delivered {line_count} lines"
    );
}

#[test]
fn w4_fix6_red08_p1_3_hsqc_ch2_rejects_two_distinct_13c_carbons_on_one_site() {
    // RED-08 P1-3: a candidate with ONE CH2 carbon must NOT satisfy two distinct CH2 HSQC
    // cross-peaks 12 ppm apart in 13C (25.0 ppm vs 37.0 ppm), whereas a candidate with TWO
    // distinct CH2 carbons must win cleanly, and true diastereotopic CH2 pairs sharing the same
    // 13C shift (|delta C| <= 0.6 ppm) must still match without contradiction.
    //
    // Ethanol (`CCO`) has 1 CH2 (~58 ppm). Feeding two CH2 cross-peaks 12 ppm apart centered on
    // ~58 ppm (52.0 ppm and 64.0 ppm) must trigger an unmatched-excess contradiction on the 2nd.
    let single_ch2_attack = CaseRefereeRequest {
        candidates: vec![CaseCandidate {
            id: "ethanol_one_ch2".to_owned(),
            label: "Ethanol (1 CH2)".to_owned(),
            smiles: "CCO".to_owned(),
            noe_distances_3d: Vec::new(),
        }],
        observed_1h_ppm: Vec::new(),
        observed_13c_ppm: Vec::new(),
        observed_hsqc: vec![(3.65, 52.0, true), (3.65, 64.0, true)],
        observed_hmbc: Vec::new(),
        observed_noesy: Vec::new(),
        observed_hrms_mh: None,
        hrms_tol_ppm: None,
    };
    let attack_report = referee_candidates(&single_ch2_attack).expect("single CH2 referee");
    let hsqc = attack_report.ranked_candidates[0]
        .hsqc
        .as_ref()
        .expect("HSQC breakdown");
    assert!(
        hsqc.contradictions >= 1,
        "1 CH2 site must NOT satisfy two distinct CH2 carbons 12 ppm apart: {hsqc:?}"
    );
    assert!(
        hsqc.satisfied_count <= 1,
        "at most 1 of two distinct-13C CH2 peaks may be satisfied by 1 CH2 site: {hsqc:?}"
    );

    // 2-CH2 isomer (1-propanol `CCCO`, CH2s at ~64 and ~26 ppm) vs 1-CH2 isomer
    // (2-methoxyethane / ethyl methyl ether `CCOC`, only 1 CH2 at ~67 ppm, no second CH2):
    // both have formula C3H8O. Two distinct CH2 peaks must select 1-propanol cleanly.
    let isomer_req = CaseRefereeRequest {
        candidates: vec![
            CaseCandidate {
                id: "ethyl_methyl_ether".to_owned(),
                label: "Ethyl methyl ether (1 CH2)".to_owned(),
                smiles: "CCOC".to_owned(),
                noe_distances_3d: Vec::new(),
            },
            CaseCandidate {
                id: "propanol_1".to_owned(),
                label: "1-Propanol (2 CH2)".to_owned(),
                smiles: "CCCO".to_owned(),
                noe_distances_3d: Vec::new(),
            },
        ],
        observed_1h_ppm: Vec::new(),
        observed_13c_ppm: Vec::new(),
        observed_hsqc: vec![
            (3.55, 64.0, true),
            (1.55, 26.0, true),
            (0.95, 10.5, false),
        ],
        observed_hmbc: Vec::new(),
        observed_noesy: Vec::new(),
        observed_hrms_mh: None,
        hrms_tol_ppm: None,
    };
    let isomer_rep = referee_candidates(&isomer_req).expect("CH2 count discrimination");
    assert_eq!(isomer_rep.winner_id, "propanol_1");
    let ether = isomer_rep
        .ranked_candidates
        .iter()
        .find(|c| c.id == "ethyl_methyl_ether")
        .unwrap();
    assert!(
        ether.hsqc.as_ref().unwrap().contradictions >= 1,
        "1-CH2 ether must get HSQC contradiction on 2 distinct CH2 carbons: {:?}",
        ether.hsqc
    );

    // Positive control: true diastereotopic CH2 pair within 0.6 ppm in 13C still matches with 0 contradictions.
    let diastereotopic_req = CaseRefereeRequest {
        candidates: vec![CaseCandidate {
            id: "ethanol".to_owned(),
            label: "Ethanol".to_owned(),
            smiles: "CCO".to_owned(),
            noe_distances_3d: Vec::new(),
        }],
        observed_1h_ppm: Vec::new(),
        observed_13c_ppm: Vec::new(),
        observed_hsqc: vec![(3.75, 58.0, true), (3.55, 58.4, true)],
        observed_hmbc: Vec::new(),
        observed_noesy: Vec::new(),
        observed_hrms_mh: None,
        hrms_tol_ppm: None,
    };
    let dias_rep = referee_candidates(&diastereotopic_req).expect("diastereotopic CH2 referee");
    let dias_hsqc = dias_rep.ranked_candidates[0].hsqc.as_ref().unwrap();
    assert_eq!(dias_hsqc.contradictions, 0);
    assert_eq!(dias_hsqc.satisfied_count, 2);
}

#[test]
fn w4_fix6_red08_p1_4_extreme_finite_inputs_roundtrip_cleanly_through_serde_json() {
    // RED-08 P1-4: extreme finite floats (1e200, 1e303, 1e305, 1e308, -1e308) must never
    // overflow intermediate sums/squares/round* helpers into f64::INFINITY or NaN.
    for extreme_mh in [1.0e303, 1.0e305, 1.0e308] {
        let req = CaseRefereeRequest {
            candidates: vec![
                CaseCandidate {
                    id: "ethanol".to_owned(),
                    label: "Ethanol".to_owned(),
                    smiles: "CCO".to_owned(),
                    noe_distances_3d: vec![(1, 2, 1.0e308), (2, 3, 2.5)],
                },
                CaseCandidate {
                    id: "dimethylether".to_owned(),
                    label: "Dimethyl ether".to_owned(),
                    smiles: "COC".to_owned(),
                    noe_distances_3d: vec![(1, 3, 1.0e306)],
                },
            ],
            observed_1h_ppm: vec![1.0e200, 1.0e308, -1.0e308],
            observed_13c_ppm: vec![1.0e308, -1.0e308],
            observed_hsqc: vec![(1.0e308, 50.0, false), (1.5, -1.0e308, true)],
            observed_hmbc: vec![(1.0e308, -1.0e308)],
            observed_noesy: vec![(1.0e308, -1.0e308, "strong".to_owned())],
            observed_hrms_mh: Some(extreme_mh),
            hrms_tol_ppm: Some(5.0),
        };

        let report = referee_candidates(&req).expect("extreme finite request must succeed");
        let encoded = serde_json::to_string(&report).expect("serialize extreme report");
        let decoded: CaseRefereeReport = serde_json::from_str(&encoded).expect(
            "serialized report must round-trip without Inf/NaN becoming null",
        );
        assert_eq!(report, decoded);

        for cand in &report.ranked_candidates {
            assert!(cand.overall_score.is_finite());
            assert!(cand.posterior_probability.is_finite());
            assert!(cand.hrms.error_ppm.unwrap().is_finite());
            assert!(cand.hrms.abs_error_ppm.unwrap().is_finite());
            assert!(cand.hrms.observed_mh.unwrap().is_finite());
            let p1 = cand.proton_1d.as_ref().unwrap();
            assert!(p1.mae_ppm.is_finite() && p1.rmsd_ppm.is_finite() && p1.max_abs_error_ppm.is_finite());
            let c1 = cand.carbon_13c.as_ref().unwrap();
            assert!(c1.mae_ppm.is_finite() && c1.rmsd_ppm.is_finite() && c1.max_abs_error_ppm.is_finite());
            assert!(cand.hsqc.as_ref().unwrap().mean_shift_distance.is_finite());
            assert!(cand.hmbc.as_ref().unwrap().score.is_finite());
            assert!(cand.noesy.as_ref().unwrap().score.is_finite());
        }
    }
}

#[test]
fn w4_fix6_red08_p1_5_noesy_enforces_shift_window_for_positive_and_absent_peaks() {
    // RED-08 P1-5: out-of-window NOESY peaks on an aliphatic molecule (cyclohexanol, ~1.2-3.6 ppm)
    // must NEVER be marked Supporting via nearest-proton fallback.
    let req = CaseRefereeRequest {
        candidates: vec![CaseCandidate {
            id: "cyclohexanol".to_owned(),
            label: "Cyclohexanol".to_owned(),
            smiles: "OC1CCCCC1".to_owned(),
            noe_distances_3d: Vec::new(),
        }],
        observed_1h_ppm: Vec::new(),
        observed_13c_ppm: Vec::new(),
        observed_hsqc: Vec::new(),
        observed_hmbc: Vec::new(),
        observed_noesy: vec![
            // Out-of-window aldehyde/aliphatic strong NOE: must be Contradicting.
            (9.80, 2.00, "strong".to_owned()),
            // Out-of-window absent NOE collapsing onto the same nearest proton (`best == None`):
            // must be Neutral, never Supporting.
            (9.80, 9.70, "absent".to_owned()),
            // Out-of-window absent NOE across distinct atoms (`d_2d > 2.2`):
            // must be Neutral, never Supporting.
            (9.80, 2.00, "absent".to_owned()),
        ],
        observed_hrms_mh: None,
        hrms_tol_ppm: None,
    };

    let report = referee_candidates(&req).expect("out-of-window NOESY referee");
    let cand = &report.ranked_candidates[0];
    let noesy = cand.noesy.as_ref().expect("NOESY breakdown");

    assert_eq!(
        noesy.satisfied_lt_4_5a, 0,
        "zero out-of-window NOESY peaks may be marked satisfied: {noesy:?}"
    );
    assert_eq!(
        noesy.contradictions_long_range, 1,
        "positive out-of-window NOE must count as contradiction: {noesy:?}"
    );
    let noesy_cits: Vec<_> = cand
        .citations
        .iter()
        .filter(|c| c.kind == EvidenceKind::Noesy)
        .collect();
    assert_eq!(noesy_cits.len(), 3);
    assert_eq!(noesy_cits[0].support, EvidenceSupport::Contradicting);
    assert_eq!(noesy_cits[1].support, EvidenceSupport::Neutral);
    assert_eq!(noesy_cits[2].support, EvidenceSupport::Neutral);
}

#[test]
fn w4_fix6_red08_p2_1_noesy_uses_r_minus_6_averaging_and_rejects_zero_distance() {
    // RED-08 P2-1: duplicate `(u, v)` entries in `noe_distances_3d` must combine via r^-6
    // averaging (`boltzmann_effective_noe_distance`) instead of `.min()`, and `d <= 0.0` must be
    // rejected so unphysical `0.0 A` never overrides valid distances.
    //
    // For equal weights on 4.20 A and 8.00 A:
    //   r_eff = ((0.5 * 4.20^-6 + 0.5 * 8.00^-6))^(-1/6) = 4.703 A >= 4.5 A (contradicts strong NOE!)
    // Whereas `.min()` would produce 4.20 A < 4.5 A (falsely satisfying the strong NOE).
    let req_avg = CaseRefereeRequest {
        candidates: vec![CaseCandidate {
            id: "conf_ensemble".to_owned(),
            label: "2-Methylcyclohexanol ensemble".to_owned(),
            smiles: "C[C@H]1CCCC[C@H]1O".to_owned(),
            noe_distances_3d: vec![(2, 7, 4.20), (2, 7, 8.00), (1, 7, 5.10)],
        }],
        observed_1h_ppm: Vec::new(),
        observed_13c_ppm: Vec::new(),
        observed_hsqc: Vec::new(),
        observed_hmbc: Vec::new(),
        observed_noesy: vec![(3.55, 1.55, "strong".to_owned())],
        observed_hrms_mh: None,
        hrms_tol_ppm: None,
    };

    let rep_avg = referee_candidates(&req_avg).expect("r^-6 averaging referee");
    let noesy_avg = rep_avg.ranked_candidates[0].noesy.as_ref().unwrap();
    assert_eq!(
        noesy_avg.contradictions_long_range, 1,
        "r^-6 average of 4.20 A and 8.00 A is ~4.703 A >= 4.5 A and must contradict strong NOE: {noesy_avg:?}"
    );
    let cit_avg = rep_avg.ranked_candidates[0]
        .citations
        .iter()
        .find(|c| c.kind == EvidenceKind::Noesy)
        .expect("NOESY citation");
    let d_eff = cit_avg.distance_angstrom.expect("effective NOE distance");
    assert!(
        (d_eff - 4.703).abs() < 0.02,
        "expected r^-6 effective distance ~4.703 A (not min 4.20 A), got {d_eff}"
    );

    // Zero distance `0.0` must be rejected and must NOT override `5.20 A`.
    let req_zero = CaseRefereeRequest {
        candidates: vec![CaseCandidate {
            id: "zero_poison".to_owned(),
            label: "Zero-distance poison check".to_owned(),
            smiles: "C[C@H]1CCCC[C@H]1O".to_owned(),
            noe_distances_3d: vec![(2, 7, 0.0), (2, 7, 5.20), (1, 7, 5.10)],
        }],
        observed_1h_ppm: Vec::new(),
        observed_13c_ppm: Vec::new(),
        observed_hsqc: Vec::new(),
        observed_hmbc: Vec::new(),
        observed_noesy: vec![(3.55, 1.55, "strong".to_owned())],
        observed_hrms_mh: None,
        hrms_tol_ppm: None,
    };
    let rep_zero = referee_candidates(&req_zero).expect("zero-distance rejection referee");
    let cit_zero = rep_zero.ranked_candidates[0]
        .citations
        .iter()
        .find(|c| c.kind == EvidenceKind::Noesy)
        .expect("NOESY citation");
    assert_eq!(cit_zero.support, EvidenceSupport::Contradicting);
    assert!(
        (cit_zero.distance_angstrom.unwrap() - 5.20).abs() < 0.01,
        "0.0 A must be rejected leaving 5.20 A, got {:?}",
        cit_zero.distance_angstrom
    );
}

#[test]
fn w4_fix6_red14_p2_7_async_stream_redacts_percent_encoded_query_secrets_and_nat64_ssrf() {
    // 1. RED-14 P1 #2: block deprecated IPv4-compatible and NAT64 SSRF encodings in async_stream.
    for blocked_url in [
        "https://[::169.254.169.254]/latest/meta-data",
        "https://[::0.0.0.0]/v1/messages",
        "https://[64:ff9b::169.254.169.254]/latest/meta-data",
        "https://[64:ff9b::0.0.0.0]/v1/messages",
        "https://[64:ff9b:1::169.254.169.254]/latest/meta-data",
    ] {
        let err = post_json_stream_cancellable(
            blocked_url,
            &[],
            &json!({}),
            Duration::from_secs(2),
            Arc::new(AtomicBool::new(false)),
            |_| Ok(()),
        )
        .expect_err(&format!("SSRF URL `{blocked_url}` must be refused"));
        assert!(
            matches!(err, AiError::Config(_)),
            "expected AiError::Config for `{blocked_url}`, got {err:?}"
        );
    }

    // 2. RED-14 P2 #7: upstream error echoing raw percent-encoded query secret must be redacted.
    let listener = TcpListener::bind("127.0.0.1:0").expect("bind mock error server");
    let addr = listener.local_addr().expect("addr");
    let encoded_secret = "abc%2Bdef%2F987654";
    let decoded_secret = "abc+def/987654";

    let server_thread = thread::spawn(move || {
        let (mut stream, _) = listener.accept().expect("accept client");
        read_http_request_head(&mut stream);
        let body = format!(
            "upstream rejected URI /v1/stream?key={encoded_secret} (decoded={decoded_secret})"
        );
        let resp = format!(
            "HTTP/1.1 401 Unauthorized\r\nContent-Type: text/plain\r\nContent-Length: {}\r\nConnection: close\r\n\r\n{}",
            body.len(),
            body
        );
        stream.write_all(resp.as_bytes()).expect("write 401");
        stream.flush().expect("flush 401");
    });

    let err = post_json_stream_cancellable(
        &format!("http://{addr}/v1/stream?key={encoded_secret}"),
        &[],
        &json!({ "stream": true }),
        Duration::from_secs(5),
        Arc::new(AtomicBool::new(false)),
        |_| Ok(()),
    )
    .expect_err("401 response must fail");
    let _ = server_thread.join();

    let msg = err.to_string();
    assert!(
        !msg.contains(encoded_secret),
        "percent-encoded query secret leaked in error body: {msg}"
    );
    assert!(
        !msg.contains(decoded_secret),
        "decoded query secret leaked in error body: {msg}"
    );
}

#[test]
fn w5_clean2_vfy10_p2_case_markdown_summary_contains_no_em_dashes() {
    // Exercise all 6 former em-dash sites in `build_markdown_summary`:
    // winner headline, missing HRMS/1H/13C table cells, supporting citations, and runner-up contradictions.
    let req = CaseRefereeRequest {
        candidates: vec![
            CaseCandidate {
                id: "para".to_owned(),
                label: "4-Bromoanisole (para)".to_owned(),
                smiles: "COc1ccc(Br)cc1".to_owned(),
                noe_distances_3d: Vec::new(),
            },
            CaseCandidate {
                id: "meta".to_owned(),
                label: "3-Bromoanisole (meta)".to_owned(),
                smiles: "COc1cccc(Br)c1".to_owned(),
                noe_distances_3d: Vec::new(),
            },
        ],
        observed_1h_ppm: Vec::new(),
        observed_13c_ppm: Vec::new(),
        observed_hsqc: vec![
            (7.52, 132.5, false),
            (7.14, 130.0, false),
            (7.04, 123.5, false),
            (6.85, 114.0, false),
            (3.80, 55.5, false),
        ],
        observed_hmbc: Vec::new(),
        observed_noesy: Vec::new(),
        observed_hrms_mh: None,
        hrms_tol_ppm: None,
    };

    let report = referee_candidates(&req).expect("CASE referee succeeds");
    let md = &report.markdown_summary;
    assert!(
        !md.contains('\u{2014}'),
        "markdown_summary must not contain U+2014 em dashes:\n{md}"
    );
    assert!(md.contains(") - score **"), "expected ASCII dash in winner headline:\n{md}");
    assert!(md.contains("| - | - | - |"), "expected ASCII dash in empty metric cells:\n{md}");
    assert!(
        md.contains("**Key supporting citations (") && md.contains("**Why runner-up (`"),
        "expected both citation sections to be rendered:\n{md}"
    );
}
