/** Stands in for the WebAssembly engine in builds that run the native one. */
function unavailable(): never {
  throw new Error("The browser engine is not part of this build of BondSmith");
}

export default async function init(): Promise<unknown> {
  return unavailable();
}
export const dispatch_json = unavailable;
export const dispatch_binary = unavailable;
