import AppKit
import Foundation
import SwiftUI
import ImageIO

private let mint = Color(red: 0.39, green: 0.89, blue: 0.83)
private let canvas = Color(red: 0.055, green: 0.065, blue: 0.085)
private let panel = Color(red: 0.105, green: 0.122, blue: 0.15)
private let muted = Color(red: 0.70, green: 0.74, blue: 0.79)

struct Target: Decodable {
    let oid: Int?
    let name: String?
    let origin: String
    let ra, dec: Double
    let epoch: Double?
    var title: String { name ?? "OID \(oid ?? 0)" }
    var coordinates: String { String(format: "RA %.7f°   Dec %+.7f°", ra, dec) }
    var identifier: String {
        var parts = [origin]
        if let oid { parts.append("OID \(oid)") }
        if let epoch { parts.append(String(format:"Epoch %.2f", epoch)) }
        return parts.joined(separator: "  ·  ")
    }
}

struct Product: Decodable {
    let key, title, path, source, note: String
    var bands: String
    let epochs: [String]
    let marker: [Double]
    let fov: Double

    struct Alignment: Decodable { let reference_count: Int }
    let registration: Alignment?
    struct Input: Decodable { let credit, uid, kind: String }
    let inputs: [Input]?

    func provenance(_ index:Int) -> String {
        guard let inputs, inputs.indices.contains(index) else { return source }
        let item = inputs[index]
        return "\(item.credit) · \(item.kind) · \(item.uid)"
    }

    var filterLabel: String {
        guard key == "unwise", epochs.count == 2 else { return bands }
        return bands + (registration != nil ? " · Gaia DR3" : " · Archive WCS")
    }

    func caption(_ index: Int) -> String {
        let label = epochs[index]
        if label.hasSuffix(" · survey span") {
            let parts = label.components(separatedBy:" – ")
            if parts.count == 2 {
                let first = String(parts[0].prefix(4))
                let last = String(parts[1].prefix(4))
                let years = first == last ? first : first + "–" + last
                return "Survey span · " + years
            }
        }
        return label.replacingOccurrences(of:" – ",with:"–")
    }
}

struct SceneImage: Identifiable {
    var product: Product
    let frames: [CGImage]
    let delay: Double
    var id: String { product.key }
    var animated: Bool { frames.count > 1 }
    var position: Int {
        let order = ["ps1","rubin","nsc","des","ls-dr10","ls-dr11","hsc-dr3","dss","ztf","skymapper","denis","2mass","2mass6x","ukidss","ukidss-las","ukidss-gcs","ukidss-gps","ukidss-dxs","ukidss-uds","uhs","cpapir","wircam","vhs","viking","vvv","vmc","unwise","spherex","sdss","euclid","decaps2","spitzer"]
        return order.firstIndex(of:id) ?? order.count
    }
    init?(_ product: Product) {
        let url = URL(fileURLWithPath:product.path)
        guard let source = CGImageSourceCreateWithURL(url as CFURL, nil),
              CGImageSourceGetCount(source) == product.epochs.count, !product.epochs.isEmpty,
              product.marker.count == 2 else { return nil }
        self.product = product
        let images = product.epochs.indices.compactMap {
            CGImageSourceCreateImageAtIndex(source, $0, [kCGImageSourceShouldCacheImmediately: true] as CFDictionary)
        }
        guard images.count == product.epochs.count else { return nil }
        frames = images
        let properties = CGImageSourceCopyPropertiesAtIndex(source, 0, nil) as? [CFString: Any]
        let gif = properties?[kCGImagePropertyGIFDictionary] as? [CFString: Any]
        delay = max(0.1, (gif?[kCGImagePropertyGIFDelayTime] as? Double) ?? 0.85)
    }
}

struct Update: Decodable {
    let type: String
    let target: Target?
    let card: Product?
    let pending: Int?
    let message: String?
    let issues: [String]?
}

@MainActor
final class Gallery: ObservableObject {
    @Published var query = ""
    @Published var radiusText = "25"
    @Published private(set) var activeRadius = 25
    var radius: Int? {
        let trimmed = radiusText.trimmingCharacters(in:.whitespacesAndNewlines)
        guard let value=Int(trimmed), (5...120).contains(value) else { return nil }
        return value
    }
    var fieldSummary: String {
        let unwiseFOV = cards.first(where: { $0.id=="unwise" })?.product.fov
        let width = activeRadius*2
        var summary = "ICRS   ·   N ↑   E ←   ·   \(width)″ field"
        if let other=unwiseFOV, abs(other-Double(width))>0.001 {
            summary += "   ·   unWISE \(other.formatted())″"
        }
        if cards.contains(where: { $0.id == "rubin" }) { summary += "   ·   Rubin 4″" }
        return summary
    }
    func chooseRadius(_ value: Int) {
        radiusText=String(value)
        if value != activeRadius || target == nil { search() }
    }
    @Published var target: Target?
    @Published var cards: [SceneImage] = []
    @Published var status = ""
    @Published var issues: [String] = []
    @Published var loading = false
    @Published var markers = true
    @Published var playing = true
    @Published var fit = true
    @Published var selected: String?
    @Published var pausedAt = Date()
    @Published var correctedBands: String?
    private var process: Process?
    private var generation = UUID()
    private var started = false
    private var decodeFailures: [String] = []
    var animations: Int { cards.filter(\.animated).count }
    func openTarget(_ url: URL) {
        guard url.scheme == "x-moca-survey-atlas", url.host == "oid",
              let oid = Int(url.lastPathComponent), oid > 0,
              url.absoluteString == "x-moca-survey-atlas://oid/\(oid)" else { return }
        if !started { start(target: String(oid)) }
        else {
            if radius == nil { radiusText = String(activeRadius) }
            query = String(oid)
            search()
        }
        NSApp.activate(ignoringOtherApps: true)
        NSApp.windows.first(where: { $0.title == "Survey Atlas" })?.makeKeyAndOrderFront(nil)
    }
    func start(target: String? = nil) {
        guard !started else { return }
        started = true
        let args = ProcessInfo.processInfo.arguments
        let saved = UserDefaults.standard.integer(forKey:"radiusArcsec")
        if (5...120).contains(saved) { radiusText=String(saved) }
        if let idx=args.firstIndex(of:"--radius"), idx+1<args.count,
           let value=Int(args[idx+1]), (5...120).contains(value) { radiusText=String(value) }
        if let target { query = target }
        else if let idx = args.firstIndex(of:"--object"), idx + 1 < args.count {
            query = args[idx+1]
        } else {
            query = UserDefaults.standard.string(forKey:"lastObject") ?? ""
        }
        if !query.isEmpty { search() }
    }
    func stop() {
        generation = UUID()
        if let process, process.isRunning { process.terminate() }
        self.process = nil
        loading = false
    }
    func togglePlay() {
        if playing { pausedAt = Date() }
        playing.toggle()
    }
    func search(refresh: Bool = false, extended: Bool = false) {
        let text = query.trimmingCharacters(in: .whitespacesAndNewlines)
        guard !text.isEmpty, let radius else { return }
        activeRadius=radius
        radiusText=String(radius)
        UserDefaults.standard.set(radius,forKey:"radiusArcsec")
        var options = refresh ? ["--refresh"] : []
        if extended { options.append("--extended") }
        run(text,options + ["--radius",String(radius),"--",text])
    }
    func inspect(_ card: SceneImage) {
        let field = URL(fileURLWithPath:card.product.path).deletingLastPathComponent().deletingLastPathComponent()
        run(field.lastPathComponent,["--detail",card.id,"--",field.lastPathComponent])
    }
    private func run(_ text:String, _ arguments:[String]) {
        stop()
        correctedBands = nil
        let token = generation
        selected = nil
        target = nil
        cards = []
        issues = []
        decodeFailures = []
        playing = true
        status = "Resolving \(text)…"
        loading = true
        let job = Process()
        let pipe = Pipe()
        job.executableURL = Bundle.main.resourceURL!.appendingPathComponent("SurveyWorker/SurveyWorker")
        job.arguments = arguments
        job.standardOutput = pipe
        job.standardError = FileHandle.nullDevice
        job.standardInput = FileHandle.nullDevice
        job.currentDirectoryURL = URL(fileURLWithPath:NSTemporaryDirectory())
        do { try job.run() }
        catch { status = error.localizedDescription; loading = false; return }
        process = job
        DispatchQueue.global(qos:.userInitiated).async { [weak self] in
            let input = pipe.fileHandleForReading
            var buffer = Data()
            while true {
                let chunk = input.availableData
                if chunk.isEmpty { break }
                buffer.append(chunk)
                while let newline = buffer.firstIndex(of:10) {
                    let line = buffer[..<newline]
                    if let update = try? JSONDecoder().decode(Update.self, from:line) {
                        DispatchQueue.main.async { [weak self] in
                            guard let self, token == self.generation else { return }
                            self.receive(update, query:text)
                        }
                    }
                    buffer.removeSubrange(...newline)
                }
            }
            DispatchQueue.main.async { [weak self] in
                guard let self, token == self.generation else { return }
                if self.loading { self.status = "Survey lookup stopped. Retry the search." }
                self.loading = false
                self.process = nil
            }
        }
    }
    func receive(_ message: Update, query: String) {
        switch message.type {
        case "target":
            target = message.target
            UserDefaults.standard.set(query, forKey:"lastObject")
            status = "Checking coverage…"
        case "progress":
            let n = message.pending ?? 0
            status = "Checking \(n) \(n == 1 ? "archive" : "archives")…"
        case "card":
            guard let product = message.card else { return }
            guard let view = SceneImage(product) else {
                decodeFailures.append("\(product.title) · Image could not be decoded")
                return
            }
            // The old UKIDSS mosaic has no programme identity. Retain it as
            // a fallback until a specific programme actually returns pixels.
            if view.id == "ukidss" && !view.animated && cards.contains(where: { $0.id.hasPrefix("ukidss-") }) { return }
            if view.id.hasPrefix("ukidss-") && selected != "ukidss" {
                cards.removeAll { $0.id == "ukidss" && !$0.animated }
            }
            cards.removeAll { $0.id == view.id }
            cards.append(view)
            cards.sort { ($0.position,$0.product.title) < ($1.position,$1.product.title) }
        case "bands": correctedBands = message.message
        case "done":
            loading = false
            issues = ((message.issues ?? []) + decodeFailures).sorted()
            status = cards.isEmpty && issues.isEmpty ? "No usable cutouts for this position." : ""
        case "error":
            status = message.message ?? "Lookup failed"
            loading = false
        default: break
        }
    }
}

struct Crosshair: Shape {
    let point: [Double]
    func path(in r: CGRect) -> Path {
        var p = Path()
        let x = r.width*point[0], y = r.height*point[1]
        let gap = max(7, r.width*0.045), outer = gap + max(7, r.width*0.042)
        for sign in [-1.0,1.0] {
            p.move(to: .init(x:x+sign*gap,y:y))
            p.addLine(to: .init(x:x+sign*outer,y:y))
            p.move(to: .init(x:x,y:y+sign*gap))
            p.addLine(to: .init(x:x,y:y+sign*outer))
        }
        return p
    }
}

struct Pixels: View {
    let card: SceneImage
    let index: Int
    let markers: Bool
    var body: some View {
        Image(decorative:card.frames[index],scale:1)
            .resizable()
            .interpolation(card.id == "unwise" || card.frames[index].width <= 25 ? .none : .high)
            .aspectRatio(1,contentMode:.fit)
            .overlay {
                if markers {
                    let cross = Crosshair(point:card.product.marker)
                    cross.stroke(.black.opacity(0.85),style:StrokeStyle(lineWidth:3.6,lineCap:.round))
                    cross.stroke(Color(red:1,green:0.72,blue:0.29),style:StrokeStyle(lineWidth:1.65,lineCap:.round))
                }
            }
    }
}

struct Flash<Content: View>: View {
    let card: SceneImage
    @ObservedObject var model: Gallery
    @ViewBuilder var content: (Int) -> Content
    var body: some View {
        if card.animated && model.playing {
            TimelineView(.periodic(from:Date(timeIntervalSinceReferenceDate:0),by:card.delay)) { time in
                content(frame(time.date))
            }
        } else {
            content(frame(model.pausedAt))
        }
    }
    func frame(_ date: Date) -> Int {
        Int(date.timeIntervalSinceReferenceDate/card.delay) % card.frames.count
    }
}

struct Tile: View {
    @ObservedObject var model: Gallery
    let card: SceneImage
    let side: CGFloat
    @State private var hover = false
    var body: some View {
        Button { model.selected = card.id } label: {
            Flash(card:card,model:model) { index in
                VStack(alignment:.leading,spacing:0) {
                    HStack(spacing:5) {
                        Text(card.product.title).font(.system(size:13,weight:.semibold)).foregroundStyle(.white)
                            .lineLimit(1).minimumScaleFactor(0.74)
                        Spacer(minLength:1)
                        if card.animated {
                            HStack(spacing:3) {
                                ForEach(0..<card.frames.count,id:\.self) { i in
                                    Circle().fill(i == index ? mint : Color.white.opacity(0.2))
                                        .frame(width:5,height:5)
                                }
                            }
                        }
                    }.padding(.horizontal,9).frame(height:27)
                    Pixels(card:card,index:index,markers:model.markers).frame(width:side,height:side)
                    VStack(alignment:.leading,spacing:3) {
                        Text(card.product.caption(index))
                            .font(.system(size:11.5,weight:.medium,design:.rounded).monospacedDigit())
                            .foregroundStyle(card.animated ? mint : Color.white.opacity(0.93))
                        Text(card.product.filterLabel).font(.system(size:11)).foregroundStyle(muted)
                    }.lineLimit(1).minimumScaleFactor(0.73)
                        .frame(maxWidth:.infinity,alignment:.leading).padding(.horizontal,9).frame(height:39)
                }.frame(width:side).background(panel).clipShape(RoundedRectangle(cornerRadius:9))
                    .overlay(RoundedRectangle(cornerRadius:9).stroke(hover ? mint : .white.opacity(0.1),lineWidth:hover ? 1.5 : 0.7))
            }
        }.buttonStyle(.plain)
            .help("\(card.product.source)\n\(card.product.epochs.joined(separator:"  /  "))\nClick to enlarge and load bands and epochs")
            .accessibilityLabel("\(card.product.title), \(card.product.filterLabel), \(card.product.epochs.joined(separator:", "))")
            .onHover { hover = $0 }
    }
}

struct Wall: View {
    @ObservedObject var model: Gallery
    func layout(_ size: CGSize) -> (Int,CGFloat) {
        let available = size.width - 36
        let n = max(1,model.cards.count)
        let minSide: CGFloat = model.fit ? 146 : 244
        let maxCols = min(n,max(1,Int((available+12)/(minSide+12))))
        var choice = (maxCols,min(350,(available-CGFloat(maxCols-1)*12)/CGFloat(maxCols)))
        if model.fit {
            var best: CGFloat = 0
            for columns in 1...maxCols {
                let rows = CGFloat((n+columns-1)/columns)
                let side = min(365,(available-CGFloat(columns-1)*12)/CGFloat(columns),
                               (size.height-22-(rows-1)*12)/rows-66)
                if side >= minSide && side > best { choice = (columns,side); best=side }
            }
        }
        return (choice.0,floor(choice.1))
    }
    var body: some View {
        GeometryReader { proxy in
            let (cols,side) = layout(proxy.size)
            ScrollView {
                LazyVGrid(columns:Array(repeating:GridItem(.fixed(side),spacing:12),count:cols),spacing:12) {
                    ForEach(model.cards) { c in Tile(model:model,card:c,side:side) }
                }.frame(maxWidth:.infinity).padding(.vertical,10)
            }
        }
    }
}

struct DetailTile: View {
    let scene: SceneImage
    let frame: Int
    let label: String
    let date: String
    let active: Bool
    let markers: Bool
    let action: () -> Void
    @State private var hover = false
    var body: some View {
        Button(action: action) {
            VStack(alignment:.leading,spacing:0) {
                Pixels(card:scene,index:frame,markers:markers)
                    .frame(maxWidth:.infinity).aspectRatio(1,contentMode:.fit)
                VStack(alignment:.leading,spacing:3) {
                    Text(label).font(.system(size:12,weight:.semibold)).foregroundStyle(active ? mint : .white)
                    Text(date).font(.system(size:11).monospacedDigit()).foregroundStyle(muted)
                }.lineLimit(1).minimumScaleFactor(0.68).padding(.horizontal,8).padding(.vertical,7)
                    .frame(maxWidth:.infinity,alignment:.leading)
            }.background(panel).clipShape(RoundedRectangle(cornerRadius:8))
                .overlay(RoundedRectangle(cornerRadius:8).stroke(active || hover ? mint : .white.opacity(0.12),lineWidth:active ? 2 : 1))
                .contentShape(Rectangle())
        }.buttonStyle(.plain).onHover { hover = $0 }
            .accessibilityLabel("\(label), \(date)").help("\(scene.product.source)\n\(label)   \(date)")
    }
}

struct Detail: View {
    @ObservedObject var model: Gallery
    let card: SceneImage
    @StateObject private var images = Gallery()
    @State private var pinned: Int?
    @State private var chosen: SceneImage?
    private var active: SceneImage { chosen ?? card }
    private var screenWidth: CGFloat { NSScreen.main?.visibleFrame.width ?? 1240 }
    private var size: CGSize {
        CGSize(width:min(1120,screenWidth-55),height:min(820,(NSScreen.main?.visibleFrame.height ?? 915)-92))
    }
    private var left: CGFloat { min(size.width*0.55,size.height-216) }
    private var bands: String { images.correctedBands ?? card.product.bands }
    private var playing: Bool { active.animated && pinned == nil && model.playing }
    private func resume() {
        pinned=nil
        chosen=nil
        if card.animated { model.playing=true }
    }
    private func pin(_ index:Int) { chosen=nil; pinned=index }
    private func select(_ item:SceneImage) {
        chosen=item
        pinned=nil
        if item.animated { model.playing=true }
    }
    private func rank(_ item:SceneImage) -> Int {
        let b=item.product.bands
        if b.hasPrefix("D"), let n=Int(b.dropFirst().prefix(1)) { return 6-n }
        return bands.components(separatedBy:" / ").firstIndex(of:b) ?? 20
    }
    private func sorted(_ group:String) -> [SceneImage] {
        images.cards.filter { $0.product.note == group }.sorted { a,b in
            if group.contains("visits") || group=="Visits" {
                if a.product.epochs[0] != b.product.epochs[0] { return a.product.epochs[0] < b.product.epochs[0] }
            }
            if rank(a) != rank(b) { return rank(a)<rank(b) }
            if a.product.bands != b.product.bands { return a.product.bands < b.product.bands }
            return (a.product.epochs[0],a.product.source)<(b.product.epochs[0],b.product.source)
        }
    }
    @ViewBuilder private var inspector: some View {
        if card.animated {
            Text("Epochs").font(.headline)
            HStack(spacing:12) {
                ForEach(card.frames.indices,id:\.self) { index in
                    DetailTile(scene:card,frame:index,label:"Epoch \(index+1)   ·   \(bands)",date:card.product.caption(index),
                               active:chosen == nil && pinned==index,markers:model.markers) { pin(index) }
                }
            }.frame(maxWidth:max(340,min(390,size.height-450)))
                .frame(maxWidth:.infinity,alignment:.leading)
        }
        HStack {
            Text("Individual bands").font(.headline)
            if images.loading { ProgressView().controlSize(.small) }
            Spacer()
            Text(images.loading ? "Loading…  \(images.cards.count)" : "\(images.cards.count) \(images.cards.count == 1 ? "image" : "images")")
                .foregroundStyle(muted).font(.callout).monospacedDigit()
        }
        if images.loading && images.cards.isEmpty {
            Text("Checking exposures and cutouts…").foregroundStyle(muted).font(.callout)
        }
        ForEach(["Blinks","Epoch 1","Epoch 2","Band images","Deep stacks","Visits","Other visits"],id:\.self) { group in
            let items = sorted(group)
            if !items.isEmpty {
                if group != "Band images" {
                    Text(group).foregroundStyle(mint).font(.system(size:12,weight:.semibold))
                }
                let columns = !card.animated && !images.loading && items.count<=4 ? 2 : 3
                LazyVGrid(columns:Array(repeating:GridItem(.flexible(),spacing:10),count:columns),spacing:10) {
                    ForEach(items) { item in
                        DetailTile(scene:item,frame:0,label:item.animated ? "▶  " + item.product.bands : item.product.bands,
                                   date:item.animated ? "\(item.frames.count) epochs" : item.product.caption(0),
                                   active:item.id==chosen?.id,markers:model.markers) { select(item) }
                    }
                }
            }
        }
        if !images.loading {
            if !images.status.isEmpty { Text(images.status).font(.callout).foregroundStyle(muted) }
            ForEach(images.issues,id:\.self) { issue in Text(issue).font(.callout).foregroundStyle(muted) }
            if !images.issues.isEmpty || !images.status.isEmpty {
                Button("Retry cutouts") { images.inspect(card) }.controlSize(.small)
            }
        }
    }
    private var preview: some View {
        VStack(alignment:.leading,spacing:11) {
            Flash(card:active,model:model) { frame in
                let i = min(pinned ?? frame,active.frames.count-1)
                Pixels(card:active,index:i,markers:model.markers)
                    .frame(width:left,height:left).clipShape(RoundedRectangle(cornerRadius:9))
                HStack(spacing:10) {
                    if chosen != nil {
                        Button(action:resume) { Label("Finder",systemImage:"arrow.uturn.backward") }
                    }
                    if active.animated {
                        Button {
                            if playing { pinned=i } else { pinned=nil; model.playing=true }
                        } label: {
                            Image(systemName:playing ? "pause.fill" : "play.fill")
                        }.help(playing ? "Pause" : "Play")
                        Button { pinned=(i+active.frames.count-1)%active.frames.count } label: {
                            Image(systemName:"chevron.left")
                        }.help("Previous epoch")
                        Text("\(i+1) / \(active.frames.count)").monospacedDigit().foregroundStyle(mint)
                        Button { pinned=(i+1)%active.frames.count } label: {
                            Image(systemName:"chevron.right")
                        }.help("Next epoch")
                    }
                    Text(active.product.caption(i)).font(.callout.monospacedDigit())
                        .lineLimit(1).minimumScaleFactor(0.75)
                    Spacer(minLength:1)
                    Button { model.markers.toggle() } label: { Image(systemName:"scope") }
                        .help("Toggle the target marker")
                }
                Text(active.product.provenance(i)).textSelection(.enabled).lineLimit(1)
                    .truncationMode(.middle).help(active.product.provenance(i))
                    .font(.callout).foregroundStyle(muted)
            }
            VStack(alignment:.leading,spacing:4) {
                if chosen == nil && !card.product.note.isEmpty { Text(card.product.note).lineLimit(1) }
                if let target=model.target { Text("Reference position   \(target.coordinates)").lineLimit(1).minimumScaleFactor(0.8) }
            }.font(.callout).foregroundStyle(muted)
            Spacer(minLength:0)
        }.frame(width:left)
    }
    var body: some View {
        VStack(alignment:.leading,spacing:16) {
            HStack {
                VStack(alignment:.leading,spacing:4) {
                    HStack(spacing:12) {
                        Text(card.product.title).font(.title2.bold())
                        if let target=model.target { Text(target.title).foregroundStyle(muted).font(.title3).lineLimit(1) }
                    }
                    let contrast = card.id == "rubin" ? "Template ↔ science · archive WCS" : (card.id == "unwise" && card.animated ? "Center-weighted + zscale" : "10″ contrast radius")
                    Text("\(chosen?.product.bands ?? bands)   ·   \(active.product.fov.formatted())″ field   ·   N ↑    E ←   ·   \(contrast)").foregroundStyle(muted)
                }
                Spacer()
                Button("Done") { model.selected=nil }.keyboardShortcut(.cancelAction)
            }
            HStack(alignment:.top,spacing:20) {
                preview
                Divider()
                ScrollView {
                    VStack(alignment:.leading,spacing:9) { inspector }
                        .padding(.trailing,12).padding(.leading,2).padding(.vertical,2)
                }
            }
        }.padding(22).frame(width:size.width,height:size.height).background(canvas)
            .onAppear { images.inspect(card) }
            .onDisappear { images.stop() }
            .onChange(of:images.correctedBands) { _,new in
                guard let new, let index=model.cards.firstIndex(where: { $0.id==card.id }) else { return }
                model.cards[index].product.bands = new
            }
            .onReceive(NotificationCenter.default.publisher(for:NSApplication.willTerminateNotification)) { _ in images.stop() }
    }
}

struct RadiusControl: View {
    @ObservedObject var model: Gallery
    @FocusState private var editing: Bool
    var body: some View {
        HStack(spacing:5) {
            Text("Radius").foregroundStyle(muted)
            TextField("25",text:$model.radiusText)
                .textFieldStyle(.plain).multilineTextAlignment(.trailing)
                .font(.system(size:14,weight:.medium).monospacedDigit()).frame(width:34)
                .focused($editing).accessibilityLabel("Radius in arcseconds")
                .onSubmit { if model.radius != nil { editing=false; model.search() } }
            Text("″").font(.system(size:16,weight:.semibold))
            Menu {
                ForEach([5,10,15,20,25,30,40,60,90,120],id:\.self) { value in
                    Button {
                        editing=false
                        model.chooseRadius(value)
                    } label: {
                        let text="\(value)″ radius  ·  \(2*value)″ field"
                        if model.radius==value { Label(text,systemImage:"checkmark") }
                        else { Text(text) }
                    }
                }
            } label: {
                Image(systemName:"chevron.down").font(.caption.bold()).frame(width:16,height:24)
            }.menuStyle(.borderlessButton).menuIndicator(.hidden).fixedSize()
                .accessibilityLabel("Choose finder radius")
        }.padding(.horizontal,10).frame(height:34)
            .background(.white.opacity(0.075),in:RoundedRectangle(cornerRadius:9))
            .overlay(RoundedRectangle(cornerRadius:9).stroke(model.radius == nil ? Color.orange : (editing ? mint : .white.opacity(0.14))))
            .help("Enter 5–120 arcseconds and press Return, or choose a preset. The square field is twice the radius.")
    }
}

private struct ArchiveLink {
    let name: String
    let url: URL
    init(_ name: String, _ address: String) { self.name=name; self.url=URL(string:address)! }
}

private let archiveLinks = [
    ArchiveLink("CADC", "https://www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/en/search/"),
    ArchiveLink("ESO Science Portal", "https://archive.eso.org/scienceportal/home"),
    ArchiveLink("MAST", "https://mast.stsci.edu/portal/Mashup/Clients/Mast/Portal.html"),
    ArchiveLink("HSCLA 2020", "https://hscla.mtk.nao.ac.jp/doc/available-data-hscla2020/"),
    ArchiveLink("IGAPS", "https://www.star.ucl.ac.uk/IGAPS/images/"),
    ArchiveLink("S-PLUS", "https://splus.cloud/"),
    ArchiveLink("J-PAS", "https://archive.cefca.es/catalogues/jpas-edr/"),
    ArchiveLink("ZFOURGE", "https://zfourge.tamu.edu/data/"),
    ArchiveLink("NOAO Deep Wide-Field Survey", "https://tuc-www.tuc.noirlab.edu/survey-archives/ndwfs/ndwfs/index.html"),
    ArchiveLink("JADES", "https://archive.stsci.edu/hlsp/jades"),
    ArchiveLink("WHT / LIRIS", "https://www.ing.iac.es/Astronomy/telescopes/wht/archive.html"),
    ArchiveLink("GTC / EMIR and OSIRIS", "https://gtc.sdc.cab.inta-csic.es/gtc/"),
    ArchiveLink("LBT / LUCI and LBC", "https://sso.ia2.inaf.it/home/"),
    ArchiveLink("Calar Alto / OMEGA2000", "https://webserv.caha.es/joomlaCMS/es/servicios/archivo-publico"),
    ArchiveLink("Subaru / SMOKA", "https://smoka.nao.ac.jp/")
]

struct Home: View {
    @StateObject var model = Gallery()
    @FocusState var focused: Bool
    @State private var showIssues = false
    var body: some View {
        VStack(spacing:0) {
            HStack(spacing:12) {
                HStack(spacing:8) {
                    Image(systemName:"magnifyingglass").foregroundStyle(muted)
                    TextField("Object name or MOCAdb OID",text:$model.query)
                        .textFieldStyle(.plain).font(.system(size:15))
                        .focused($focused).onSubmit { focused=false;model.search() }
                    if !model.query.isEmpty {
                        Button { model.query="";focused=true } label: { Image(systemName:"xmark.circle.fill").foregroundStyle(muted) }
                            .buttonStyle(.plain).help("Clear search")
                    }
                }.padding(.horizontal,11).frame(maxWidth:390,minHeight:34)
                    .background(.white.opacity(0.075),in:RoundedRectangle(cornerRadius:9))
                    .overlay(RoundedRectangle(cornerRadius:9).stroke(focused ? mint.opacity(0.8) : Color.white.opacity(0.14)))
                RadiusControl(model:model)
                if model.radius == nil { Text("5–120″").foregroundStyle(.orange).font(.callout) }
                Button { focused=false;model.search() } label: {
                    Text("Find").font(.system(size:13,weight:.semibold))
                        .foregroundStyle(canvas).padding(.horizontal,15).frame(height:32)
                        .background(mint,in:RoundedRectangle(cornerRadius:9))
                        .contentShape(Rectangle())
                }.buttonStyle(.plain)
                    .opacity(model.radius == nil || model.query.trimmingCharacters(in:.whitespacesAndNewlines).isEmpty ? 0.45 : 1)
                    .disabled(model.radius == nil || model.query.trimmingCharacters(in:.whitespacesAndNewlines).isEmpty)
                Button { model.search(refresh:true) } label: { Image(systemName:"arrow.clockwise") }
                    .help("Check the archives again").disabled(model.radius == nil || model.query.isEmpty || model.loading)
                Menu {
                    Button("Search extra WFCAM, VISTA and J-PAS / J-PLUS visits") { model.search(extended:true) }
                        .disabled(model.radius == nil || model.query.isEmpty || model.loading)
                    Divider()
                    Section("Archive access") {
                        ForEach(archiveLinks, id: \.name) { entry in
                            Link(entry.name,destination:entry.url)
                        }
                    }
                } label: { Image(systemName:"archivebox") }
                .menuStyle(.borderlessButton).fixedSize().help("Additional visits and public archive portals")
                Spacer()
                Button { model.togglePlay() } label: {
                    Label(model.playing ? "Pause" : "Play",systemImage:model.playing ? "pause.fill" : "play.fill")
                        .frame(minWidth:60)
                }.disabled(model.animations==0)
                Toggle(isOn:$model.markers) { Label("Markers",systemImage:"scope") }
                    .toggleStyle(.button).tint(mint).help("Show the fixed reference position")
                Picker("Grid size",selection:$model.fit) {
                    Text("Fit").tag(true)
                    Text("Large").tag(false)
                }.pickerStyle(.segmented).frame(width:116).labelsHidden()
            }.padding(.horizontal,19).padding(.vertical,13)
            if let t=model.target {
                HStack(alignment:.center,spacing:17) {
                    VStack(alignment:.leading,spacing:4) {
                        Text(t.title).font(.system(size:21,weight:.semibold)).lineLimit(1).textSelection(.enabled)
                        Text(t.identifier).foregroundStyle(muted).font(.system(size:12)).lineLimit(1)
                    }
                    Divider().frame(height:31)
                    VStack(alignment:.leading,spacing:4) {
                        Text(t.coordinates).font(.system(size:12,design:.monospaced)).textSelection(.enabled)
                        Text(model.fieldSummary).foregroundStyle(muted).font(.system(size:12))
                            .help("North up, east left. Gaia DR3 marks locally aligned unWISE blinks. Archive WCS marks blinks without that correction. Other surveys use a 10″ contrast radius where possible.")
                    }.fixedSize()
                    Spacer()
                    if model.loading { ProgressView().controlSize(.small) }
                    VStack(alignment:.trailing,spacing:4) {
                        Text("\(model.cards.count) finders   ·   \(model.animations) animated")
                            .font(.system(size:13,weight:.medium)).monospacedDigit()
                        if !model.status.isEmpty { Text(model.status).foregroundStyle(muted).font(.callout).lineLimit(1) }
                        else {
                            Button { showIssues.toggle() } label: { Label("Coverage",systemImage:"info.circle") }
                                .buttonStyle(.plain).foregroundStyle(mint).popover(isPresented:$showIssues) {
                                    VStack(alignment:.leading,spacing:10) {
                                        Text("Archive coverage").font(.headline)
                                        Text("Rubin uses the expected position at the science visit on a 4″ field. Other crosshairs show the catalog position at its reference epoch. Each blink uses a fixed sky grid. Open a finder to see additional same-filter blinks and step through visits. Survey spans describe the mosaic as a whole. Gaia DR3 labels identify unWISE blinks aligned on nearby reference stars. Archive WCS means no Gaia correction was available. Small apparent motions may remain. Both displays use center weighting and bounded zscale across W1, W2 and both epochs. Other surveys use a 10″ contrast radius with a wider fallback for sparse or blank centers.").foregroundStyle(muted)
                                        if !model.issues.isEmpty { Divider() }
                                        if !model.issues.isEmpty {
                                            ScrollView {
                                                VStack(alignment:.leading,spacing:7) {
                                                    ForEach(model.issues,id:\.self) { issue in Text(issue).font(.callout) }
                                                }.frame(maxWidth:.infinity,alignment:.leading)
                                            }.frame(maxHeight:230)
                                        }
                                    }.padding(18).frame(width:385)
                                }
                        }
                    }.fixedSize()
                }.padding(.horizontal,20).padding(.bottom,11)
            }
            Divider()
            if model.cards.isEmpty {
                Spacer()
                VStack(spacing:14) {
                    if model.loading { ProgressView().controlSize(.large) }
                    else { Image(systemName:"scope").font(.system(size:46,weight:.light)).foregroundStyle(mint) }
                    Text(model.status.isEmpty ? "Find an object across surveys" : model.status)
                        .font(.title3).foregroundStyle(.secondary).multilineTextAlignment(.center).frame(maxWidth:600)
                }
                Spacer()
            } else { Wall(model:model) }
        }.background(canvas).preferredColorScheme(.dark).tint(mint)
            .frame(minWidth:890,minHeight:570)
            .sheet(isPresented:Binding(get:{ model.selected != nil },set:{ if !$0 { model.selected=nil } })) {
                if let card=model.cards.first(where:{ $0.id == model.selected }) {
                    Detail(model:model,card:card).id(card.product.path).preferredColorScheme(.dark)
                }
            }
            .onOpenURL { url in model.openTarget(url); focused = false }
            .task {
                // Allow the launch URL to arrive before restoring the previous search.
                do { try await Task.sleep(nanoseconds: 200_000_000) } catch { return }
                model.start()
                focused = model.query.isEmpty
            }
            .onDisappear { model.stop() }
            .onReceive(NotificationCenter.default.publisher(for:NSApplication.willTerminateNotification)) { _ in model.stop() }
    }
}

final class Delegate: NSObject, NSApplicationDelegate {
    func applicationShouldTerminateAfterLastWindowClosed(_ sender: NSApplication) -> Bool { true }
    func applicationDidFinishLaunching(_ notification: Notification) {
        NSApp.activate(ignoringOtherApps:true)
        // A previously closed single-window scene may be restored hidden.
        DispatchQueue.main.asyncAfter(deadline:.now()+0.55) {
            guard !NSApp.windows.contains(where: { $0.isVisible && $0.canBecomeMain }) else { return }
            if let atlas = NSApp.windows.first(where: { $0.title=="Survey Atlas" && $0.canBecomeMain }) {
                atlas.makeKeyAndOrderFront(nil)
            } else {
                _ = NSApp.delegate?.applicationShouldHandleReopen?(NSApp,hasVisibleWindows:false)
            }
        }
    }
}

@main
struct SurveyAtlas: App {
    @NSApplicationDelegateAdaptor(Delegate.self) var delegate
    var body: some Scene {
        Window("Survey Atlas",id:"atlas") { Home() }
            .defaultSize(width:1420,height:950)
            .windowResizability(.contentMinSize)
    }
}
