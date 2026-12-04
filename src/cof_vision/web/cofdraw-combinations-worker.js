"use strict";
importScripts("./cofdraw-library.js");

self.addEventListener("message", event => {
  self.postMessage(self.COFdrawLibrary.startingCombinations(event.data));
});
