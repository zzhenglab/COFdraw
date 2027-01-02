import UIKit
import WebKit

@main
final class DrawingApp: UIResponder, UIApplicationDelegate {
    var window: UIWindow?

    func application(_ app: UIApplication, didFinishLaunchingWithOptions options: [UIApplication.LaunchOptionsKey: Any]?) -> Bool {
        let window = UIWindow(frame: UIScreen.main.bounds)
        window.rootViewController = Editor()
        window.makeKeyAndVisible()
        self.window = window
        return true
    }
}

final class Editor: UIViewController, WKNavigationDelegate, WKDownloadDelegate {
    private let home = URL(string: "https://zzhenglab.github.io/COFdraw/")!
    private let browser = WKWebView()
    private var files: [ObjectIdentifier: URL] = [:]

    override func viewDidLoad() {
        super.viewDidLoad()
        view.backgroundColor = .white
        view.addSubview(browser)
        browser.translatesAutoresizingMaskIntoConstraints = false
        let safe = view.safeAreaLayoutGuide
        NSLayoutConstraint.activate([
            browser.topAnchor.constraint(equalTo: safe.topAnchor),
            browser.leadingAnchor.constraint(equalTo: safe.leadingAnchor),
            browser.trailingAnchor.constraint(equalTo: safe.trailingAnchor),
            browser.bottomAnchor.constraint(equalTo: safe.bottomAnchor)
        ])
        browser.navigationDelegate = self
        browser.allowsBackForwardNavigationGestures = true
        browser.load(URLRequest(url: home))
    }

    func webView(_ webView: WKWebView, decidePolicyFor action: WKNavigationAction,
                 decisionHandler: @escaping (WKNavigationActionPolicy) -> Void) {
        guard let url = action.request.url else { decisionHandler(.cancel); return }
        let local = url.scheme == "https" && url.host == home.host && url.path.hasPrefix(home.path)
        if action.shouldPerformDownload && (local || url.scheme == "blob") {
            decisionHandler(.download)
        } else if local && action.targetFrame != nil && url.path == home.path {
            decisionHandler(.allow)
        } else {
            decisionHandler(.cancel)
            if url.scheme == "https", action.navigationType == .linkActivated {
                UIApplication.shared.open(url)
            }
        }
    }

    func webView(_ webView: WKWebView, navigationAction: WKNavigationAction, didBecome download: WKDownload) {
        download.delegate = self
    }

    func download(_ download: WKDownload, decideDestinationUsing response: URLResponse,
                  suggestedFilename: String, completionHandler: @escaping (URL?) -> Void) {
        let folder = FileManager.default.temporaryDirectory.appendingPathComponent(UUID().uuidString)
        let name = (suggestedFilename as NSString).lastPathComponent
        guard !name.isEmpty, ![".", "..", "/"].contains(name) else { completionHandler(nil); return }
        do {
            try FileManager.default.createDirectory(at: folder, withIntermediateDirectories: true)
            let file = folder.appendingPathComponent(name)
            files[ObjectIdentifier(download)] = file
            completionHandler(file)
        } catch {
            completionHandler(nil)
            alert("Could not save the file.", retry: false)
        }
    }

    func downloadDidFinish(_ download: WKDownload) {
        guard let file = files.removeValue(forKey: ObjectIdentifier(download)) else { return }
        let share = UIActivityViewController(activityItems: [file], applicationActivities: nil)
        share.popoverPresentationController?.sourceView = view
        share.popoverPresentationController?.sourceRect = CGRect(x: view.bounds.midX, y: view.bounds.midY, width: 1, height: 1)
        share.completionWithItemsHandler = { _, _, _, _ in
            try? FileManager.default.removeItem(at: file.deletingLastPathComponent())
        }
        present(share, animated: true)
    }

    func download(_ download: WKDownload, didFailWithError error: Error, resumeData: Data?) {
        if let file = files.removeValue(forKey: ObjectIdentifier(download)) {
            try? FileManager.default.removeItem(at: file.deletingLastPathComponent())
        }
        alert("Could not download the file.", retry: false)
    }

    func webView(_ webView: WKWebView, didFailProvisionalNavigation navigation: WKNavigation!, withError error: Error) {
        if (error as NSError).code != NSURLErrorCancelled {
            alert("Connect to the internet to open COFdraw Online.", retry: true)
        }
    }

    #if targetEnvironment(simulator)
    func webView(_ webView: WKWebView, didFinish navigation: WKNavigation!) {
        guard ProcessInfo.processInfo.arguments.contains("-checkEditor") else { return }
        webView.evaluateJavaScript("document.querySelector('header').innerText") { result, _ in
            guard let text = result as? String, text.contains("COFdraw"), text.contains("Agent skill"), text.contains("Full package") else { return }
            let target = FileManager.default.temporaryDirectory.appendingPathComponent("editor-ready")
            try? text.write(to: target, atomically: true, encoding: .utf8)
        }
    }
    #endif

    private func alert(_ text: String, retry: Bool) {
        let box = UIAlertController(title: "COFdraw", message: text, preferredStyle: .alert)
        if retry {
            box.addAction(UIAlertAction(title: "Retry", style: .default) { [weak self] _ in
                guard let self else { return }
                self.browser.load(URLRequest(url: self.home))
            })
        }
        box.addAction(UIAlertAction(title: "Close", style: .cancel))
        present(box, animated: true)
    }
}
